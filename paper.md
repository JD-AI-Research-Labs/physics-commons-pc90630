# Entanglement of purification near a product of faithful Gaussian states

**Partial result for [PC-90630](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90630).** A finite convex optimization gives both the unrestricted and Gaussian one-copy entanglement of purification to additive error $O(t^4\log(1/t))$ when the cross covariance is $tK$. The lower bound allows purifying spaces of arbitrary separable dimension, without a smoothness hypothesis on the competing purifications.

## 1. Statement

Use $[R_i,R_j]=2i\Omega_{ij}$ and vacuum covariance $I$, with real symmetrized covariances. Remove first moments by local displacement. Fix $a,b$ modes and local covariance matrices $A,B$ with

$$
 G_A=A+i\Omega_A>0,\qquad G_B=B+i\Omega_B>0.
$$

Fix any real $2a\times2b$ matrix $K$. Write $\rho_t$ for the centered Gaussian state with covariance

$$
 V_t=\begin{pmatrix}A&tK\\tK^T&B\end{pmatrix}.
$$

This is strictly physical for sufficiently small $t>0$. All constants below may depend on $A,B,K$. Define $E_P$ as the infimum of $S(AA')$ over all pure extensions on $AA'BB'$ and $E_P^G$ as the infimum with Gaussian extensions and arbitrary finite ancillary mode counts. Both are measured in bits. We use natural logs for the cost functions.

For complex $2a\times2b$ matrices $X$ define the real-linear map and spectral function

$$
 \mathcal L(X)=2\operatorname{Re}\!\left[G_A^{1/2} X (G_B^{1/2})^T\right],
 \qquad F(X)=\sum_j s_j(X)^2\log\frac{e}{s_j(X)^2},
$$

where $s_j$ are singular values, square roots of positive matrices are Hermitian, $T$ means ordinary transpose, and a zero singular value contributes zero. Use the Frobenius norm throughout.

**Theorem.** For $t\downarrow0$, put

$$
 m(t)=\min_{\mathcal L(X)=tK,\ \|X\|\le1/4} F(X).
$$

Then

$$
 m(t)-O(t^4\log(1/t))\ \le\ (\log 2)\,E_P(\rho_t)
 \ \le\ (\log 2)\,E_P^G(\rho_t)
 \ \le\ m(t)+O(t^4\log(1/t)).
 \tag{1}
$$

In particular both quantities in bits have the same expansion

$$
 t^2\left[\|Y\|^2\log_2(1/t^2)
      +\sum_j s_j(Y)^2\log_2\frac{e}{s_j(Y)^2}\right]
      +O\!\left(\frac{t^2}{\log(1/t)}\right),\qquad
 Y=\mathcal L^*(\mathcal L\mathcal L^*)^{-1}K.
 \tag{2}
$$

Here the adjoint uses the real Frobenius inner product. The common approximation (1) is more precise than (2), even when there are inverse-log corrections to (2). In the nontrivial case $K\ne0$ the two optima agree to relative error $O(t^2)$. No universal equality at fixed nonzero $t$ is claimed.

### The convex program

The map is onto by invertibility of the square roots. The scalar function $f(x)=x^2\log(e/x^2)$, with $f(0)=0$, is continuously differentiable and strictly convex on $[-1/4,1/4]$ by its second derivative off zero. Thus $F$ is convex there in matrix norm. Indeed it is half the trace of $f$ of the Hermitian dilation with off-diagonal blocks $X,X^\dagger$. Diagonalize the average and use scalar Jensen in each of its eigenvectors. On a ball of radius $Ct$ the Lipschitz constant is $O(t\log(1/t))$ by the scalar derivative bound and the singular-value perturbation inequality. The constant radius in the optimization simply confines this local expansion to a convex domain.

Testing $tY$ gives $m(t)=O(t^2\log(1/t))$. A minimizer $X$ exists by compactness, and $\|X\|=O(t)$ since $F(X)\ge\|X\|^2\log(e/\|X\|^2)$, increasing as a function of $\|X\|$ on this ball. Write $X=t(Y+Z)$, $\mathcal L(Z)=0$. Then

$$
 F(X)/t^2=(\|Y\|^2+\|Z\|^2)\log(1/t^2)+F(Y+Z)
$$

by orthogonality. On the bounded set of possible $Z$, $F(Y+Z)\ge F(Y)-C\|Z\|$. Minimizing this quadratic lower estimate and testing $Z=0$ proves (2) given (1).

## 2. A Gaussian lift of every small feasible matrix

Start from local pure Gaussian purifications $u_0,v_0$ of $A,B$ using respectively $a,b$ extra modes. In local Williamson coordinates one can use independent two-mode squeezed vacua and then undo the coordinate changes on the physical modes. Their physical-to-ancilla covariance blocks are invertible because every symplectic eigenvalue exceeds one.

In the vacuum coordinates of the local preparations, each physical quadrature acting on $u_0$ creates a single excitation. Let $D_A$ denote the map with columns $R_i u_0$ and let $U_0=D_A G_A^{-1/2}$. These columns form an orthonormal basis of the $2a$-dimensional one-excitation space since $D_A^\dagger D_A=G_A$. The analogous basis for $v_0$ is $W_0$. Choose vacuum creation operators for these two bases, denoted by $c_i^\dagger,d_j^\dagger$. In these coordinates apply the two-party squeezing unitary

$$
 \exp\left[\sum_{ij}\big(Z_{ij} c_i^\dagger d_j^\dagger
       -\overline{Z}_{ij} c_i d_j\big)\right].
$$

Equivalently, diagonalize the coefficient matrix by separate passive mode changes and apply two-mode squeezers of parameters $s_j(Z)$. Apply the local preparations to obtain the output. Its term linear in $Z$ is $\sum Z_{ij}U_{0,i}\otimes W_{0,j}$ in the output basis. Consequently the cross covariance has differential $\mathcal L(Z)$ by taking twice the real part of its matrix element against the product. Explicitly, $\langle u_0|R_k|U_{0,i}\rangle=(G_A^{1/2})_{ki}$ and the analogous formula on Bob's side explains the ordinary transpose. The two local covariances are even in $Z$, and the cross covariance is odd, by parity on either party. All are real analytic by finite-dimensional symplectic matrix exponentiation.

We now fix both local covariances exactly. Allow a further small symplectic transformation within each party. On Alice's side, any desired symmetric covariance differential $D$ is achieved by the infinitesimal substitution $R\mapsto R+H R'$ with $H=D(C^T)^{-1}/2$, where $C$ is the original physical-to-ancilla covariance block and $R'$ denotes the ancillary quadratures. The differential is $HC^T+CH^T=D$. To see that the substitution is available, take a symplectic Lie algebra generator with zero diagonal blocks and upper-right block $H$. Its lower-left block $J$ is determined by $H\Omega_{A'}+\Omega_A J^T=0$. Exponentiate this generator. Use independent symmetric coordinates on Bob's side.

The implicit function theorem now solves the two local covariance equations with corrections of order $\|Z\|^2$. The full cross block between the two parties before these corrections is $O(\|Z\|)$, so after correction the physical cross covariance is still

$$
 \Phi(Z)=\mathcal L(Z)+O(\|Z\|^3).
$$

For any small $X$ solve $\Phi(X+T)=\mathcal L(X)$ with $T$ restricted to the orthogonal complement of $\ker\mathcal L$. The derivative on that complement is invertible at zero. The same theorem yields $T=O(\|X\|^3)$, as follows also by inserting the local solution into this display. The physical Gaussian marginal is therefore exactly $\rho_t$ for feasible $X$. All moment adjustments outside the two-party squeezer are local unitaries.

Take $X$ minimizing $m(t)$. The entropy in nats of the constructed pure state across the two parties is

$$
 \sum_j g(\sinh^2 s_j(X+T)),\qquad
 g(x)=(1+x)\log(1+x)-x\log x.
$$

This follows directly from the geometric Schmidt probabilities of each two-mode squeezed vacuum. The small-parameter expansion $g(\sinh^2 s)=f(s)+O(s^4\log(1/s))$ and the Lipschitz estimate for $F$ give the upper bound in (1).


## 3. Uniform control of arbitrary purifications

Let $L=\log(1/t)$. It suffices to consider purifications of entropy at most $C t^2 L$ nats with $C$ large enough by §2. Write the Schmidt decomposition across $AA':BB'$ separating the largest term,

$$
 \Psi=\sqrt{1-p}\,u\otimes v+\chi,\qquad
 \chi\in u^\perp\otimes v^\perp,\qquad \|\chi\|^2=p.
$$

The entropy is at least $-\log(1-p)$, so $p\to0$, and also at least $p\log(1/p)$. Hence $p=O(t^2)$ uniformly. The trivial product case can be set aside. The local physical state on Alice's side satisfies

$$
 \rho_A=(1-p)\rho_A^u+\rho_A^\chi,
$$

where superscripts denote partial traces of the corresponding, possibly unnormalized, vector states. The cross terms vanish by orthogonality on Bob's side. The same holds for Bob. In particular every physical polynomial moment needed below is finite with bounds independent of the ancillary spaces. Indeed the two positive summands are dominated by the fixed Gaussian marginal. Apply this to squared norms of quadrature words, using positive truncations for unbounded operators. We denote unnormalized vector expectations by $\langle\cdot\rangle_\chi$ and similarly for other vectors.

Write $\mu_i=\langle R_i\rangle_u$ and let $G_u$ be the Gram matrix of $(R_i-\mu_i)u$. Define $\nu_j,G_v$ on Bob's side using quadratures $S_j$. Cauchy–Schwarz and the uniform moment bounds first give

$$
 \mu=O(\sqrt p),\qquad G_u=G_A+O(\sqrt p),
$$

and similarly for $v$. For example, $\langle R_i R_j\rangle_\chi=O(\sqrt p)$ using the fourth moments. Thus the two Gram matrices stay uniformly positive definite. As in §2 orthonormalize these centered columns by multiplying on the right by $G_u^{-1/2},G_v^{-1/2}$, obtaining isometries $U,W$ with ranges in $u^\perp,v^\perp$. Decompose orthogonally

$$
 \chi=\zeta+\xi,\qquad
 \zeta=(U\otimes W)\sum_{ij} X_{ij}|i\rangle |j\rangle,
 \qquad r=\|\xi\|,\qquad \|X\|^2+r^2=p,
$$

where $\zeta$ is the orthogonal projection onto the tensor product of the two column spaces. The matrix $X$ is exactly the part of $\chi$ seen by first-order cross moments.

### Moment estimates with the projection error retained

All fixed quadrature words applied to a column of $U,W$ have bounded norm by the preceding domination and bounded change of basis. In particular a fixed word applied to $\zeta$ has norm $O(\sqrt p)$. By the triangle inequality the local eighth moments of $\xi$ are uniformly bounded. For a physical quadrature $R_i$, Hölder on its spectral measure gives

$$
 \langle R_i^2\rangle_\xi
 \le \langle R_i^8\rangle_\xi^{1/4} r^{3/2}
 =O(r^{3/2}).
$$

Thus $\langle R_i^2\rangle_\chi=O(p+r^{3/2})$ by the squared triangle inequality. This improves the local Gram estimates and controls the product of means,

$$
 G_u-G_A,\ G_v-G_B=O(p+r^{3/2}),\qquad
 |\mu_i\nu_j|=O\big(p(p+r^{3/2})\big).
 \tag{3}
$$

Indeed bound second moments by Cauchy–Schwarz and use $(1-p)\mu_i=-\langle R_i\rangle_\chi$, with $|\langle R_i\rangle_\chi|\le\sqrt{p\langle R_i^2\rangle_\chi}$.

There is an important cancellation in $\langle R_i S_j\rangle_\zeta$. The compressed operators $U^\dagger R_i U$ and $W^\dagger S_j W$ are $O(\sqrt p)$ in norm. Before centering and orthonormalization their entries are third moments in $u,v$. Every ordered third moment of the fixed centered local Gaussian is zero by parity. Every corresponding moment in $\chi$ is $O(\sqrt p)$ by Cauchy–Schwarz using the sixth moments. The centering corrections are $O(\sqrt p)$ as well. Hence the expectation on $\zeta$ is $O(p^2)$. The mixed terms between $\zeta$ and $\xi$ are $O(\sqrt p\,r)$ since $\|R_i S_j\zeta\|=O(\sqrt p)$. The term on $\xi$ is $O(r^{3/2})$ by the preceding second-moment estimates. We conclude that

$$
 |\langle R_i S_j\rangle_\chi|=O(p^2+\sqrt p\,r+r^{3/2}).
 \tag{4}
$$

Now evaluate the exact cross covariance in $\Psi$,

$$
 tK_{ij}=(1-p)\mu_i\nu_j
   +2\sqrt{1-p}\operatorname{Re}
       [G_u^{1/2} X (G_v^{1/2})^T]_{ij}
   +\langle R_i S_j\rangle_\chi .
$$

Indeed $R_i u$ and $S_j v$ lie in the respective centered column spaces plus their base vectors, so the off-diagonal matrix element involves only $\zeta$. By (3), (4) and smoothness of the square roots on uniformly positive matrices,

$$
 \|\mathcal L(X)-tK\|\le C(t^3+t r+r^{3/2}).
 \tag{5}
$$

These estimates used only the prescribed local marginals and the physical second cross moments.

### Entropy cost of the missing component

Identify the Schmidt coefficient array of $\chi$ with a Hilbert–Schmidt matrix in product bases extending the columns of $U,W$. Its squared singular values $\lambda_j$ sum to $p$, and those of $X$ satisfy $s_j(X)^2\le\lambda_j$ in decreasing order, by compression. Pad with zeros as needed. For $0\le x\le y\le p$,

$$
 y\log(1/y)-x\log(1/x)\ge (y-x)(\log(1/p)-1).
$$

Sum this inequality and include $-(1-p)\log(1-p)\ge p-Cp^2$. The full entropy in nats is at least

$$
 F(X)+r^2\log(1/p)-Cp^2.
 \tag{6}
$$

The estimate also holds for infinite entropy by nonnegative summation for small $p$.

Correct $X$ to a feasible matrix using a fixed right inverse of $\mathcal L$. By (5) both matrices are $O(t)$ and the correction costs at most $C t L(t^3+t r+r^{3/2})$ in $F$. Combining with (6) and $\log(1/p)\ge L$ for small $t$, the entropy is at least

$$
 m(t)+L\,[r^2-C(t^4+t^2 r+t r^{3/2})].
$$

For all $r\ge0$ the bracket is bounded below by $-C' t^4$, by setting $r=t^2 z$ and using that $z^2-C(1+z+z^{3/2})$ is bounded below. This proves (1) without assuming an optimizer exists or that its ancillary dimension, energy or dependence on $t$ is controlled.


## 4. A two-mode example with no vacuum eigenvalue

Let $A=B=v I_2$ with $v>1$ and $K=I_2$. Both global symplectic eigenvalues $v\pm t$ exceed one when $0<t<v-1$. We have

$$
 Y=I_2/(2\sqrt{v^2-1}).
$$

Indeed $G_A^{1/2}(G_A^{1/2})^T=\sqrt{v^2-1}\,I_2$, so $Y$ is feasible for $K$. It is orthogonal to $\ker\mathcal L$ by taking the trace in the constraint. Since both singular values coincide, the gradient at $tY$ is proportional to $Y$. Thus $tY$ is itself optimal by convexity, with no inverse-log corrections to the convex program. For $v=2$ the common formula in bits is

$$
 \frac{t^2}{6}\log_2\frac{12 e}{t^2}+O(t^4\log(1/t)).
$$

One can exhibit the upper construction explicitly. Use two cross-party two-mode squeezers with identical parameter $s$, on $A B'$ and $A' B$. Follow them by local two-mode squeezers of parameter $r$ on $AA'$ and $BB'$. Multiplication of the quadrature matrices gives local variance $\cosh(2r)\cosh(2s)$ and physical cross covariance $\sinh(2r)\sinh(2s) I_2$. Choose

$$
 d=v^2-1-t^2,\qquad x=\frac{2t^2}{d+\sqrt{d^2-4t^2}},
 \qquad \sinh^2(2s)=x,\qquad
 \cosh(2r)=v/\sqrt{1+x}.
$$

The smaller root $x$ tends to zero and yields exactly the prescribed state. The entropy of the displayed purification in nats is $2g((\sqrt{1+x}-1)/2)$. This gives an explicit upper bound. The additional argument in [the Gaussian reduction](gaussian.md) proves its global Gaussian optimality for sufficiently small $t>0$.

## 5. Scope and related results

- [Windt, Jahn, Eisert and Hackl, *Local optimization on pure Gaussian state manifolds*, Conjecture 1](https://arxiv.org/pdf/2009.11884v3#page=27) poses Gaussian optimality. [The Physics Commons proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5028) asks for unrestricted one-copy equality or a certified counterexample. This is a partial result. See [the additional comparison](comparison.md) for an exponentially small bound on the possible gap.
- [Camargo, Hackl, Heller, Jahn and Windt, *Long-distance entanglement of purification and reflected entropy in conformal field theory*, Eqs. (7)–(22)](https://arxiv.org/pdf/2102.00013#page=2) discuss logarithmic enhancement and perturbative minimization of the leading coefficient. Here the finite program includes the singular-value entropy term. The uniform lower bound treats competitors separately at each $t$, including nonsmooth choices and unrestricted ancillary spaces. These fixed-finite-mode estimates need no conformal field theory hypothesis and imply no uniform continuum limit.
- [Qian and Yu, #5351](https://github.com/OpenRSI-Foundation/physics-commons/issues/5351) and [Kuang, #5398](https://github.com/OpenRSI-Foundation/physics-commons/issues/5398) give exact results for passive splittings or products of active and passive pairs with vacuum input. The present weak-correlation neighborhood includes globally faithful states. [Titov, #5307](https://github.com/OpenRSI-Foundation/physics-commons/issues/5307) addresses mode counts within Gaussian purifications. No ancillary-count theorem is assumed here.
- The formation and channel problems in [arXiv:2608.01909](https://arxiv.org/abs/2608.01909), [arXiv:2611.22915](https://arxiv.org/abs/2611.22915) and [Gao and Adesso, arXiv:2611.33955](https://arxiv.org/pdf/2611.33955#page=5) involve different optimizations. The classical mixture of coherent states in [the comparison proof](comparison.md) concerns only a local Gaussian reference.
- For conventions and background see [Weedbrook et al., *Gaussian Quantum Information*](https://arxiv.org/abs/1110.3234). The calculations in [verify.py](verify.py) illustrate the linear maps, the explicit purification, the stationary gradient and the entropy comparison. Theorems (1) and (7) are analytic.
