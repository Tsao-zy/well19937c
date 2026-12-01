"""Bit-exact Apache Commons Math 3 ``Well19937c`` for Python.

The generator reproduces ``org.apache.commons.math3.random.Well19937c``
value for value, including the seeding routine and the Box-Muller Gaussian
transform, so a Python program can consume the same random stream as a Java
program using commons-math3.

Example
-------
>>> from well19937c import Well19937c
>>> g = Well19937c(20210616)
>>> g.next_gaussian()
0.18777755005217356
>>> g.gaussians(3)                      # one C call, numpy array
array([ 0.18777755,  1.82165947, -0.90457749])
"""

from ._well19937c import Well19937c as _Core

__version__ = "0.1.0"
__all__ = ["Well19937c", "gaussians", "uniforms", "raw", "__version__"]

try:
    import numpy as _np
except ImportError:  # pragma: no cover - numpy is optional
    _np = None


def _require_numpy():
    if _np is None:
        raise ImportError(
            "numpy is required for the batch helpers; "
            "use next_double()/next_gaussian() instead"
        )


class Well19937c(_Core):
    """Bit-exact port of ``org.apache.commons.math3.random.Well19937c``.

    Single-value methods are the C implementations and add no Python frame
    beyond the call itself. The batch helpers below fill a numpy array in one
    call, which is the fastest way to draw many values.
    """

    __slots__ = ()

    #: Java ``nextDouble()``
    random = _Core.next_double
    #: Java ``nextDouble()``
    uniform = _Core.next_double
    #: Java ``nextGaussian()``
    normal = _Core.next_gaussian

    def __init__(self, seed=0):
        super().__init__(int(seed))

    def gauss(self, mu=0.0, sigma=1.0):
        """Return ``mu + sigma * next_gaussian()``.

        Equivalent to :meth:`random.Random.gauss`, but built on the
        commons-math3 Gaussian transform.
        """
        return mu + sigma * _Core.next_gaussian(self)

    def normalvariate(self, mu=0.0, sigma=1.0):
        """Alias for :meth:`gauss`."""
        return self.gauss(mu, sigma)

    def raw(self, n):
        """Return ``n`` raw 32-bit outputs as a ``uint32`` array."""
        _require_numpy()
        out = _np.empty(n, dtype=_np.uint32)
        self.fill_raw(out)
        return out

    def uniforms(self, n):
        """Return ``n`` doubles in ``[0, 1)`` as a ``float64`` array."""
        _require_numpy()
        out = _np.empty(n, dtype=_np.float64)
        self.fill_double(out)
        return out

    def gaussians(self, n, mu=0.0, sigma=1.0):
        """Return ``n`` normal deviates as a ``float64`` array.

        Parameters
        ----------
        n : int
            Number of values.
        mu : float, optional
            Mean, applied as ``out = mu + sigma * out``.
        sigma : float, optional
            Standard deviation, applied before the mean so that the result
            matches ``mu + sigma * next_gaussian()`` bit for bit.
        """
        _require_numpy()
        out = _np.empty(n, dtype=_np.float64)
        self.fill_gaussian(out)
        if sigma != 1.0:
            out *= sigma
        if mu != 0.0:
            out += mu
        return out


def gaussians(seed, n, mu=0.0, sigma=1.0):
    """Return ``Well19937c(seed).gaussians(n, mu, sigma)``."""
    return Well19937c(seed).gaussians(n, mu, sigma)


def uniforms(seed, n):
    """Return ``Well19937c(seed).uniforms(n)``."""
    return Well19937c(seed).uniforms(n)


def raw(seed, n):
    """Return ``Well19937c(seed).raw(n)``."""
    return Well19937c(seed).raw(n)
