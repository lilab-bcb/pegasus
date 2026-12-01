import logging
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest
from pegasusio import MultimodalData, UnimodalData
from scipy.sparse import csr_matrix

import pegasus as pg


@pytest.mark.parametrize("channel_attr", ["Channel", "missing", None])
def test_infer_doublets_improved_ignores_channel_attr(channel_attr, tmp_path):
    rng = np.random.default_rng(42)
    channels = pd.Categorical(["a", "b"] * 80)
    profiles = rng.gamma(2, 1, size=(5, 40))
    counts = csr_matrix(rng.poisson(profiles[np.arange(len(channels)) % 5]), dtype=np.int32)
    data = MultimodalData(UnimodalData(
        {"barcodekey": [f"cell{i}" for i in range(len(channels))], "Channel": channels},
        {"featurekey": [f"gene{i}" for i in range(counts.shape[1])]},
        {"counts": counts},
        {"genome": "test", "modality": "rna"},
    ))
    pg.qc_metrics(data)
    pg.identify_robust_genes(data)
    pg.log_norm(data)
    pg.pca(data, n_components=20, n_jobs=1)

    logger = logging.getLogger("pegasus.tools.doublet_detection")
    with patch.object(logger, "warning", wraps=logger.warning) as warn:
        pg.infer_doublets(
            data, method="improved", channel_attr=channel_attr, n_jobs=1,
            min_cell=100, plot_hist=str(tmp_path / "sample"), manual_correction="0.003",
        )

    if channel_attr is None:
        warn.assert_not_called()
    else:
        warn.assert_called_once()
        message = warn.call_args.args[0]
        assert f"Ignoring channel_attr={channel_attr!r}" in message
        assert "one sample" in message

    scores = data.obs["doublet_score"]
    assert np.isfinite(scores).all() and (scores > 0).all()
    assert data.uns["doublet_threshold"] == 0.003
    assert "doublet_thresholds" not in data.uns
    np.testing.assert_array_equal(data.obs["pred_dbl"], scores > 0.003)
    assert list(tmp_path.glob("*.dbl.png")) == [tmp_path / "sample.dbl.png"]
