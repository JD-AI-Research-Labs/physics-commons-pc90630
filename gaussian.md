# Exact reduction of the Gaussian optimization near a faithful product

Keep the hypotheses of [the main paper](paper.md). Here we identify the Gaussian reference in [the exponential comparison](comparison.md) as a global Gaussian optimum at small $t$. We also give a closed formula for the isotropic example.

**Theorem.** For sufficiently small $t$, the Gaussian infimum equals the minimum of a strongly convex function on a fixed small ball in $\ker\mathcal L$ (real dimension $4ab$). Evaluating the function requires the local solution of smooth covariance equations on $2a$ and $2b$ total modes of the two parties. The minimizing matrix in the coordinates below is unique. This says nothing about uniqueness of purifications before fixing coordinates.

[Submission #5307](https://github.com/OpenRSI-Foundation/physics-commons/issues/5307) treats the mode count for arbitrary Gaussian marginals. We give the local reduction independently to control the coordinates and convexity uniformly in the sizes of the purifying spaces.

## 1. Normalized physical rows

Discard displacements on the ancillary modes. By [the pure Gaussian mode decomposition](https://arxiv.org/abs/quant-ph/0209026), represent any candidate by a two-party squeezing matrix $Z$ as in §2 of the main paper, followed by arbitrary local Gaussian unitaries. Denote the real physical quadrature rows of these two local transformations by $P_A,P_B$. Write

$$
 \mathcal H(Z)=\sum_j g(\sinh^2 s_j(Z)).
$$

It suffices to consider candidates costing at most $C t^2 L$ nats, where $L=\log(1/t)$ and $C$ is a fixed large constant by the upper construction. Necessarily $\|Z\|_F=O(t)$ uniformly in both mode counts. Indeed each singular value is small, then their squared sum is small since $g(\sinh^2 s)\ge s^2$ near zero. With $h=\sum s_j^2$ the total cost is at least $c h\log(1/h)$ for small $h$ by the scalar expansion.

Set $A_0=P_A P_A^T$, $B_0=P_B P_B^T$. The local covariances just after squeezing lie between $I$ and $(1+C' t^2)I$ by the singular value decomposition. Thus $A_0=A+O(t^2)$ and similarly on Bob's side. These vacuum covariances are strictly physical. The map from a physical quadrature label to its one-excitation column on Alice's vacuum has Gram matrix $A_0+i\Omega_A$ by the canonical commutation relations. After a passive choice of input coordinates its columns are exactly

$$
 \begin{pmatrix}(A_0+i\Omega_A)^{1/2}\\0\end{pmatrix}.
$$

This requires at least $2a$ modes on Alice's side. Unitary changes in the one-excitation basis are precisely passive mode changes, which can be absorbed into $Z$ with no change in singular values. The real and imaginary parts of each column determine the whole corresponding row of $P_A$, since $q|0\rangle=|1\rangle$ and $p|0\rangle=i|1\rangle$. Conversely these columns give canonical rows for any nearby $A_0$ because the imaginary Gram part is fixed, and can be completed to a symplectic matrix by a symplectic basis of the orthogonal complement for the symplectic form. The same holds on Bob's side. These normalized rows are smooth in $A_0,B_0$ and vanish on all modes beyond the first $2a,2b$ respectively.

## 2. Local equations and strong convexity

First use only these minimal sizes. The map from $(A_0,B_0,X)$ to the three physical covariance blocks after squeezing with $X$ and applying the normalized rows is analytic. At $(A,B,0)$ the differential is

$$
 (\delta A_0,\delta B_0,\delta X)\ \longmapsto\
 (\delta A_0,\delta B_0,\mathcal L(\delta X))
$$

by the one-excitation calculation in the main paper. Use $u=\Pi_{\ker\mathcal L} X$ as an additional output, with real orthogonal projection. This enlarged map has invertible differential. Consequently all nearby solutions for the target blocks $A,B,tK$ are parameterized smoothly by $u$ on a sufficiently small fixed ball. Denote the matrix by $X(u,t)$. In particular

$$
 \Pi_{\ker\mathcal L}X(u,t)=u.
$$

The cost on this ball is $\mathcal H(X(u,t))$. On matrices of Frobenius norm at most $\delta$, the function $\mathcal H$ is strongly convex with modulus at least $c\log(1/\delta)$ for small $\delta$. Indeed the scalar even function has second derivative, for $s\ne0$,

$$
 \frac{d^2}{ds^2}g(\sinh^2s)
   =2\cosh(2s)\log(\coth^2 s)-4 .
$$

Its first derivative extends continuously to zero. Subtract a suitable multiple of $s^2$ and apply the Hermitian dilation trace argument in the main paper. This bound is independent of dimension. At fixed minimal sizes the norm of the gradient is $O(\delta\log(1/\delta))$ by the scalar first derivative.

Choose a small parameter ball and $t$ range mapping into that $\delta$-ball, with second derivatives of the inverse chart bounded independently of the shrinkage. In the first-order strong convexity inequality between $X(u,t),X(v,t)$ the positive quadratic remainder is at least $c'\log(1/\delta)\|u-v\|^2$ by projection. Replacing the displacement in the linear term by its differential at $u$ costs at most $C\delta\log(1/\delta)\|u-v\|^2$. This proves strong convexity in $u$. The minimum is interior for small $t$ by the feasible $O(t)$ construction and the projection constraint on the boundary.

## 3. Uniform removal of extra modes

For arbitrary larger sizes write $Z=\widehat X+Y$, with $\widehat X$ supported in the first $2a\times 2b$ block and $Y$ zero on that block. Use the same rows and discard the extra modes by replacing $Z$ with $X$. The physical covariance changes in norm by at most $C\|Y\|_F^2$ with dimension-independent $C$.

One way to verify this uniform estimate is to use the quadrature generator $T(Z)$ of simultaneous two-party squeezing. It is real linear in the real and imaginary entries and has operator norm $\|Z\|_{\rm op}$ by passive singular value decomposition. The covariance before the local rows is $\exp(T)\exp(T)^T$. Its second differential along $T(Y)$ is bounded by $C\|Y\|_F^2$ on a bounded generator ball, by termwise norm estimates of the exponential series. At $\widehat X$ the first differential vanishes after restriction to the retained modes. In fact the unperturbed generator is block diagonal between retained and extra modes, and $T(Y)$ has zero retained-to-retained block. The normalized physical rows only see the retained block and are uniformly bounded. This proves the estimate.

Use the inverse chart of §2 with the kernel projection held fixed to repair the covariance error, producing a feasible minimal matrix $X'$ with $\|X'-X\|_F\le C\|Y\|_F^2$. Since $X',X=O(t)$ this changes the cost by at most $CtL\|Y\|_F^2$. But

$$
 \mathcal H(Z)\ge\mathcal H(X)+c L\|Y\|_F^2 .
$$

Indeed the derivative at $\widehat X$ in the direction $Y$ vanishes by the singular-value derivative with zero derivative at zero, and strong convexity applies at radius $O(t)$. Thus for small $t$ no candidate with $Y\ne0$ improves the minimum. When $Y=0$ it already has a minimal representative. This proves the theorem.

The reference $\Psi_*$ of the comparison proof can be taken to have this minimizing cost. To see the agreement of charts directly, start with its local preparation at the origin, using exactly the one-excitation basis convention above. For nearby $A_0,B_0$ use the local correction parameters of [the main paper](paper.md) to set the vacuum local covariances to those values. Normalize their one-excitation columns by passive changes depending smoothly on the parameters via the polar decomposition. This gives the normalized rows and a choice of local completion near the original one. The resulting minimal solution tends to the origin of the comparison chart. Thus it is feasible in the local minimization used there, up to local ancillary unitaries. Conversely that local minimum is itself a Gaussian competitor.

## 4. Exact answer within the Gaussian family for an isotropic pair

Take $A=B=vI_2$ with $v>1$ and $K=I_2$. Let $s,r,x$ be the small-branch parameters of §4 of the main paper. Then for all sufficiently small positive $t$,

$$
 E_P^G(\rho_t)=\frac{2}{\log 2}\,
 g\!\left(\frac{\sqrt{1+x}-1}{2}\right),\qquad
 0\le E_P^G(\rho_t)-E_P(\rho_t)\le C e^{-c/t}.
$$

We prove the first equality by stationarity and the strong convexity just established. The second estimate then follows from [the comparison](comparison.md).

Write $a,a',b,b'$ here for the vacuum annihilation operators of the four modes. In these coordinates the two physical annihilation operators after the cross squeezers of strength $s$ and local squeezers of strength $r$ are

$$
 A_f=u a+v_1 b+w a'^\dagger+z b'^\dagger,\qquad
 B_f=u b+v_1 a+w b'^\dagger+z a'^\dagger,
$$

where $(u,v_1,w,z)=(c_r c_s,s_r s_s,s_r c_s,c_r s_s)$ and $c_h=\cosh h,\ s_h=\sinh h$. The use of $v_1$ distinguishes a coefficient from the physical variance $v$. Set

$$
 T=A_f^\dagger A_f+B_f^\dagger B_f,\qquad
 P=A_f^\dagger B_f+B_f^\dagger A_f,\qquad
 U=uw+v_1 z,\quad W=uz+v_1 w .
$$

Applied to vacuum, the coefficients of the two pair-creation sums
$a^\dagger a'^\dagger+b^\dagger b'^\dagger$ and $a^\dagger b'^\dagger+b^\dagger a'^\dagger$ are $(U,W)$ for $T$ and $(W,U)$ for $P$. In the same input coordinates the entropy gradient vector $G$ of [§1 of the comparison](comparison.md) has corresponding coefficients $(0,\ell c_s s_s)$ with $\ell=-\log(\tanh^2 s)$. Indeed its number operators act after the cross squeezers and before the local ones. Since

$$
 U^2-W^2=(\sinh^2(2r)-\sinh^2(2s))/4>0
$$

for small $t$, the physical quadratic

$$
 \ell c_s s_s\,\frac{U P-W T}{U^2-W^2}
$$

has exactly the required two-excitation part. Adding a real constant matches the vacuum part as well. This is the vector identity (8), so the entropy differential vanishes for every physical-covariance-preserving Gaussian variation.

The displayed purification is a small-squeezing candidate. Its normalized coordinate $u$ from §2 (unrelated to the mode coefficient above) is interior to the parameter ball. Local symplectic completions with the same physical rows differ by a final transformation on ancillary modes alone, since the physical rows have fixed symplectic complement. Thus stationary variation also holds in the normalized coordinates. Strong convexity gives the claimed global Gaussian minimum. The argument does not specify a numerical radius of validity in $t$.
