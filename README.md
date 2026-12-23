# How much can a non-Gaussian purification save near a product state?

Partial solution to [Physics Commons PC-90630](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90630), [proposal #5028](https://github.com/OpenRSI-Foundation/physics-commons/issues/5028).

Take any two fixed finite-mode Gaussian marginals with all symplectic eigenvalues strictly above vacuum. Give their joint Gaussian state cross covariance $tK$, with fixed real $K$. Let $E_P$ be the least entropy in bits across the two parties in a purification, allowing arbitrary separable ancillary spaces, and $E_P^G$ the Gaussian infimum over all finite ancillary mode counts.

## An exponentially small possible gap

For sufficiently small $t>0$, with constants depending on the fixed data,

$$
 0\le E_P^G-E_P\le C e^{-c/t},\qquad c>0 .
$$

This applies even if a competing purification changes discontinuously with $t$. It includes states with no vacuum symplectic eigenvalue anywhere in the physical system. **Exact equality for general Gaussian states remains open.** The estimate allows an exponentially small improvement and supplies no numerical radius in $t$.

The proof separates the largest Schmidt term of an arbitrary competitor and controls the entropy of the remainder by convexity. At a stationary Gaussian purification, a physical quadratic generates the relevant entropy gradient. The fixed Gaussian tails bound the error from this unbounded operator.

## What can be computed?

- The first two terms of both optima come from a minimum-norm linear problem. A finite convex program approximates each up to $O(t^4\log(1/t))$.
- In the same regime the **exact Gaussian** problem reduces to a strongly convex minimization in $4ab$ real variables for $a,b$ physical modes. The reduction eliminates extra ancillary modes independently of [#5307](https://github.com/OpenRSI-Foundation/physics-commons/issues/5307).
- As an example, take two modes with local covariance $2I_2$ and cross covariance $tI_2$, using vacuum covariance $I_2$. Both optima are

$$
 \frac{t^2}{6}\log_2\!\left(\frac{12e}{t^2}\right)+O(t^4\log(1/t)).
$$

[Section 4 of the Gaussian reduction](gaussian.md) gives a closed expression for the exact Gaussian value for all sufficiently small $t$. The same expression is exponentially accurate for unrestricted purifications.

## Proof and reproduction

1. [Main paper](paper.md) gives the definitions, common convex program, two coefficients, physical example and literature comparison.
2. [Exponential comparison](comparison.md) proves the uniform bound against all purifications.
3. [Gaussian reduction](gaussian.md) proves the exact local reduction over arbitrary finite Gaussian environments and the closed formula for the isotropic pair.

The results are analytic. Physics Commons specifies expert review. The [supplementary diagnostics](verify.py) use Python and NumPy. From this folder run

```sh
python3 -I -B verify.py
```

[Recorded output](check_output.txt) was produced with Python 3.12.13 and NumPy 2.5.5. The script checks the physical covariance differential, the explicit Gaussian purification and its gradient identity, and the finite-matrix entropy inequality. The table reports the entropy of the constructed purification. Its last column divides the error of the two-term prediction by $t^4\log(1/t)$. The sampled $t$ values illustrate identities and do not establish a range of optimality.

[Research log](log.md) · [Licenses](LICENSE.md)

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex with GPT-6, including delegated Codex agents, conducted the research, prepared the proofs and computation and checked the materials. No independent human verification is claimed.
