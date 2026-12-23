# Diagram IIc: code

Contributions to the electron's anomalous magnetic moment, units (α/π)²:

```
IIc       = −½ ln(λ²/m²) − 67/24 + π²/18 + (π²/3) ln 2 − ½ ζ(3)     finite part −0.564020941344683
IId       = +½ ln(λ²/m²) + 11/24 − π²/18                            finite part −0.089978022282742
IIc + IId = −7/3 + (π²/3) ln 2 − ½ ζ(3)                              −0.653998963627425
```

The derivation is written out in `../derivation.html` and `../iic-report.pdf`, with conventions, reconstructed
assumptions and limits. It was produced by an AI assistant and has not been reviewed by a physicist.

## Run it

Tested with FORM 5.0.1, Python 3, sympy 1.14, mpmath 1.3, python-flint 0.9, numpy 2.5.

```
pip install -r requirements.txt
form amplitudes.frm          # traces and projection on F2(0)          -> data/*.txt
form four_dim.frm            # subtracted integrands in d = 4          -> data/four_dim.txt
python3 derive.py            # reduction, renormalisation, results     (about 6 s, output in results.txt)
python3 constant.py          # the constant π² ln 2 − 3/2 ζ(3)         (output in constant.txt)
python3 check_4d.py          # second route, numerical, d = 4          (about 20 s on 4 cores, output in check_4d.txt)
```

The files in `data/` are included, so the Python scripts also run without FORM.

| File | Content |
|---|---|
| `amplitudes.frm` | Amplitudes from the Feynman rules, traces in d dimensions, derivative in q, integrals J(a1..a5) |
| `ibp.py` | Integration by parts (Laporta) with exact rational coefficients in d |
| `derive.py` | Master integrals, counterterms, IIc, IId, IIa, I. Literature values appear only in part 4 of the output |
| `constant.py` | Numerical check of every step of the analytic derivation of N |
| `four_dim.frm`, `check_4d.py` | Subtracted integrands of IIc (form of Eq. 42) and IId, direct quadrature |
| `cloud.py` | Rewrites the quadrature nodes as the point cloud of the site (`../assets/cloud-data.js`) |
