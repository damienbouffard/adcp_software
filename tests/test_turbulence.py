"""Structure function method on synthetic turbulence with a known dissipation rate."""
import unittest

import numpy as np

from adcp_pipeline.turbulence import C2, structure_function_fit


def kolmogorov(epsilon, samples, dr, n, rng):
    """Profiles with D(r) = C2 epsilon^(2/3) r^(2/3) (random-phase Fourier series)."""
    k = 2 * np.pi * np.fft.rfftfreq(n, dr)[1:]
    dk = k[0]
    # one-sided spectrum a k^(-5/3); 2.0092 = integral of x^(-5/3) (1 - cos x)
    a = C2 * epsilon ** (2 / 3) / (2 * 2.0092)
    amplitude = np.sqrt(a * k ** (-5 / 3) * dk) / 2  # irfft doubles each mode: variance a k^(-5/3) dk
    spectrum = np.zeros((samples, len(k) + 1), complex)
    spectrum[:, 1:] = amplitude * (rng.normal(size=(samples, len(k))) + 1j * rng.normal(size=(samples, len(k))))
    return np.fft.irfft(spectrum, n, axis=1).T * n


class StructureFunction(unittest.TestCase):
    def test_known_dissipation_and_noise(self):
        rng = np.random.default_rng(1)
        epsilon, dr, noise = 1e-6, 0.05, 0.005
        # generated 16 times finer than the bins, so that small scales are present
        field = kolmogorov(epsilon, 512, dr / 16, 2 ** 17, rng)[16000:16960:16]
        field += rng.normal(0, noise, field.shape)
        eps, A, N, r2 = structure_function_fit(field, dr, r_max=1.0)
        middle = slice(15, 45)
        self.assertAlmostEqual(np.median(eps[middle]) / epsilon, 1.0, delta=0.2)
        self.assertAlmostEqual(np.median(N[middle]) / (2 * noise ** 2), 1.0, delta=0.5)
        self.assertGreater(np.median(r2[middle]), 0.95)


if __name__ == "__main__":
    unittest.main()
