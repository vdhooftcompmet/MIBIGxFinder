"""Shared test helpers."""

import numpy as np
import pytest


@pytest.fixture
def write_spectra():
    """Writes a tiny library spectra file as matchms saves it, with the given spectrum_idx values."""
    def _write(path, ids=(1, 2)):
        from matchms import Spectrum
        from matchms.exporting import save_as_parquet

        spectra = [
            Spectrum(
                mz=np.array([100.0, 200.0]), intensities=np.array([0.5, 1.0]),
                metadata={"spectrum_idx": i, "precursor_mz": 300.0, "inchikey": "AAAAAAAAAAAAAA-BBBBBBBBBB-N"},
            )
            for i in ids
        ]
        save_as_parquet(spectra, str(path))
        return path
    return _write
