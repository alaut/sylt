"""Ring and bunch parameters shared by the examples, in SI units."""

from scipy.constants import eV, giga, kilo, mega, micro, milli, nano

ring_properties = {
    "R": 100,  # mean radius (m)
    "h": 8,  # RF harmonic number
    "Vg": 80 * kilo,  # RF voltage (V)
    "gamma_t": 6.1,  # transition gamma
    "beta": 17,  # average beta function (m)
    "D": (2.66, 0),  # average dispersion (m)
    "b": (73 * milli, 35 * milli),  # pipe half-apertures (m)
}

bunch_properties = {
    "E": 2.938272 * giga * eV,  # total energy (J)
    "sig_w": 5 * mega * eV,  # rms energy spread (J)
    "sig_tau": 30 * nano,  # rms bunch length (s)
    "sig_eps": 1 * micro,  # rms transverse emittance (m rad)
}
