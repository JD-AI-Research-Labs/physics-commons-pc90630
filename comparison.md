# An exponentially small upper bound on the Gaussian advantage gap

Use the notation of [the main paper](paper.md), in particular $V_t$ with faithful fixed local Gaussian states and cross block $tK$. The main paper gives an explicit convex approximation to each optimum. Here we estimate their **difference** more sharply.

**Theorem.** For some $c,C,t_0>0$ depending only on the fixed data, there is a Gaussian purification using $a,b$ extra modes with entropy $S_*(t)$ in bits such that for $0<t<t_0$

$$
 0\le E_P^G(\rho_t)-E_P(\rho_t)
 \le S_*(t)-E_P(\rho_t)\le C e^{-c/t}.
 \tag{7}
$$

Thus every algebraic order of the weak-correlation expansion is insensitive to the Gaussian restriction. This comparison makes no assumption that a complete expansion exists. The remaining error could be nonzero. We use nats below, absorbing conversion factors into constants, and write $L=\log(1/t)$. Positive constants $C,c$ can change between estimates.

## 1. A stationary Gaussian purification and its entropy gradient

We give details about stationarity because the minimization over arbitrary purifications is infinite dimensional.

### A local chart

Use the product of the two minimal local Gaussian preparations in §2 of the main paper as the origin. A local chart for centered pure Gaussian states up to phase is provided by

1. the complex two-party squeezing matrix $Z$ of §2,
2. the two real symmetric local correction parameters of §2,
3. arbitrary local symplectic transformations on the purifying modes alone, applied last.

To verify this claim, in vacuum coordinates the real tangent space of centered pure Gaussian rays consists of arbitrary *complex* two-excitation vectors. Indeed infinitesimal quadratic unitaries act on vacuum by a pair creation term and a phase, and arbitrary coefficients of pair creation can be prescribed by adding the adjoint term in the generator. Equivalently the stabilizer is the passive unitary group. The cross excitations are supplied by the entries of $Z$. On Alice's side the purely local tangent dimension is $2a(2a+1)$. The $a(2a+1)$ covariance parameters map onto the physical symmetric matrices by §2. The same number of ancillary symplectic parameters give independent vectors in the kernel. In fact the physical-to-ancilla covariance block $C_A$ is invertible and varies as $C_A H^T$ for an ancillary generator $H$. This proves independence, and the argument on Bob's side is identical. The chart follows by the inverse function theorem.

Impose the two local physical covariance constraints as in §2, eliminating the correction parameters. The last, purely ancillary group does not affect the constraints or the cost. Minimize

$$
 \sum_j g(\sinh^2 s_j(Z))
$$

over a fixed small closed ball in $Z$ with $\Phi(Z)=tK$. The construction of §2 gives a feasible $Z=O(t)$ and an objective $O(t^2L)$. Compactness gives a minimizer, which is $O(t)$ by the same small-singular-value estimate as in §1 of the main paper. It is interior to the ball for small $t$. Let $\Psi_*$ be this Gaussian purification with the final ancillary transformations set to the identity. It is stationary under the full centered pure Gaussian constraint. Indeed the physical covariance map has surjective differential at the origin by §2 and therefore also near it, with a bounded right inverse.

### Gradient as a physical quadratic

Write the Schmidt decomposition of $\Psi_*$ across the parties using local Gaussian coordinates in which the joint state is a product of two-mode squeezed vacua and unused vacuum modes. Its largest squared Schmidt coefficient is $w_*$. Define

$$
 G=\sum_{\lambda_j>0}\sqrt{\lambda_j}\log(w_*/\lambda_j)\,|e_j f_j\rangle
$$

in this decomposition, where $\lambda_j$ are the squared coefficients. In particular $G$ is orthogonal on **each** side to the largest Schmidt vector. If $z_k=\tanh^2 s_k(Z)>0$, then $G$ is equivalently $\sum_k(-\log z_k)N_k\Psi_*$, using Alice's number operators for the paired modes and omitting zero parameters. The Schmidt probabilities are independent geometric laws. Hence

$$
 \|G\|\le C tL,
$$

since each number variable has second moment $z_k(1+z_k)/(1-z_k)^2$ and $\sqrt{z_k}\,|\log z_k|=O(tL)$ uniformly for $0<z_k\le Ct^2$.

Along every smooth centered pure Gaussian variation, the entropy differential is $2\operatorname{Re}\langle G,\dot\Psi\rangle$. For clarity, the spectral function in the chart is continuously differentiable even at zero squeezing. This follows by applying the continuously differentiable even function $s\mapsto g(\sinh^2 s)$ to the Hermitian dilation of $Z$ and taking half the trace. The trace differential is the trace against the scalar derivative by polynomial approximation of that derivative on a compact interval. For real diagonal variations at a singular value decomposition, the formula with $G$ follows by differentiating the geometric probabilities (at zero both derivatives vanish). For an imaginary diagonal variation in a nonzero pair, it is just a phase change on one mode. Off-diagonal variations have zero differential on both sides by averaging independent opposite phase rotations on paired modes, with independent rotations on unused modes. These rotations preserve the diagonal squeezing and $G$. For all local Gaussian variations both differentials vanish, since a local Hermitian generator has real diagonal matrix elements in the Schmidt basis. This verifies the formula on the whole chart, including degeneracies.

By stationarity, the differential is a real linear combination of physical covariance differentials. Thus there is a Hermitian physical quadratic $D$, a real combination of symmetrized products of physical quadratures, whose coefficients are $O(tL)$, with

$$
 \operatorname{Re}\langle G-D\Psi_*,\dot\Psi\rangle=0
$$

on the entire centered Gaussian tangent space. The coefficient bound follows by taking the bounded right inverse in the chart and the norm estimate on $G$. In vacuum coordinates at $\Psi_*$ both $G$ and $D\Psi_*$ belong to the vacuum plus the two-excitation space, since both arise by applying Hermitian quadratics. All complex two-excitation directions occur in the tangent space. The remaining coefficient along $\Psi_*$ is real and $O(tL)$ by the fixed physical moments. Adding a real constant to $D$ gives the **vector identity**

$$
 G=D\Psi_*,\qquad \text{all coefficients of }D\text{ are }O(tL).
 \tag{8}
$$

This promotes Gaussian stationarity to a usable equality against arbitrary changes of purification. It uses no differentiation of entropy on an infinite-dimensional neighborhood of general states.

## 2. Comparing the leading Schmidt vectors

Take a competitor $\Psi$ of entropy at most that of $\Psi_*$. Separate the largest terms as in the main paper,

$$
 \Psi=\sqrt w\,u v+\chi,\qquad
 \Psi_*=\sqrt{w_*}\,u_* v_*+\chi_*,
 \qquad 1-w,\ 1-w_*=O(t^2).
$$

Here products of vectors denote tensor products. The estimates on the largest terms follow from §3 of the main paper. Embed the purifying spaces locally into common separable spaces, allowing unused extra dimensions. Choose these embeddings to align $u$ with $u_*$ and $v$ with $v_*$ by maximizing their overlaps on the respective ancillary spaces. This is possible by the Schmidt decomposition or polar decomposition, with unused complements enlarged to allow isometric extensions. In particular one can represent the two local weighted purifications on Alice's side by the positive square roots of their physical densities, followed by the optimizing polar factor. These embeddings act on the whole states. They preserve (8), as $D$ acts only on the physical systems.

Set $r=\|\chi-\chi_*\|$. We will show that

$$
 \|u-u_*\|^2+\|v-v_*\|^2
       \le C r^2+ C e^{-c/t}.
 \tag{9}
$$

The need for this step is that entropy is insensitive to the directions of the two leading local Schmidt vectors.

### A domination estimate for the Gaussian reference

Let $\tau$ be Alice's fixed physical marginal and write

$$
 \tau=P+Q=P_*+Q_*,
 \qquad P=w\,\operatorname{Tr}_{A'}|u\rangle\langle u|,
 \qquad Q=\operatorname{Tr}_{A'BB'}|\chi\rangle\langle\chi|,
$$

and similarly for the reference. The decompositions hold since each residual is orthogonal on Bob's side to the leading vector. We claim

$$
 \tau\le C P_*+T,\qquad T\ge0,\quad\operatorname{Tr}T\le C e^{-c/t}.
 \tag{10}
$$

Work in fixed Williamson coordinates of $\tau$, with covariance $V>I$. The state $P_*/w_*$ has a centered Gaussian covariance $V_*=V+O(t)$, since the leading Schmidt vector is the local vacuum in the two-party squeezing construction followed by the smooth local preparations. Passive changes in the singular value decomposition leave that vacuum invariant. Both states are therefore mixtures of coherent states, with classical centered Gaussian displacements of covariances $V-I,V_*-I$ respectively, as follows directly by convolution of characteristic functions. The ratio of the first density to the second is at most $C\exp(Ct|x|^2)$, bounded on $|x|^2\le1/t$. The omitted positive mixture from the first density has trace at most $C e^{-c/t}$ by a Gaussian tail estimate. As $w_*$ stays bounded away from zero this proves (10).

### A square-root comparison

For any finite measurement on Alice's physical system write $p_i,q_i,p_{*,i},q_{*,i},h_i$ for the outcome weights of $P,Q,P_*,Q_*,T$. For each outcome $p_i+q_i=p_{*,i}+q_{*,i}\le C p_{*,i}+h_i$. Consequently

$$
 \sum_i(\sqrt{p_i}-\sqrt{p_{*,i}})^2
 \le C'\sum_i(\sqrt{q_i}-\sqrt{q_{*,i}})^2+4\operatorname{Tr}T
 \le C' r^2+4\operatorname{Tr}T.
 \tag{11}
$$

Indeed if the total outcome weight exceeds $2h_i$, the ratio $(\sqrt{q_i}+\sqrt{q_{*,i}})/(\sqrt{p_i}+\sqrt{p_{*,i}})$ is bounded by $2\sqrt{2C}$ and the differences of the unsquared weights are opposite. Otherwise bound the left summand by $4h_i$. The last step is the reverse triangle inequality on applying each square root of the measurement effect to $\chi,\chi_*$.

For completeness, the left side in (11) can approach the squared distance between the optimally aligned weighted purifications,

$$
 \|\sqrt w\,u-\sqrt{w_*}\,u_*\|^2
 =\operatorname{Tr}(P+P_*)-2\|\sqrt P\sqrt{P_*}\|_1 .
$$

The formula follows by polar decomposition. To realize the right side by measurement in finite dimensions, diagonalize the positive solution of $M P_* M=P$, given by sandwiching the square root of $\sqrt{P_*}P\sqrt{P_*}$ by $P_*^{-1/2}$. Its eigenbasis has $p_i=m_i^2 p_{*,i}$, hence the sum of outcome square-root products is $\operatorname{Tr} M P_*=\|\sqrt P\sqrt{P_*}\|_1$. Here $P_*$ is faithful. In infinite dimensions use the same argument on increasing finite-rank compressions tending strongly to identity, adding the complementary outcome. The compressions converge in trace norm, their positive square roots in Hilbert–Schmidt norm and the products in trace norm. The square-root convergence also follows from operator norm convergence by continuous functional calculus, followed by weak Hilbert–Schmidt convergence against finite-rank tests and convergence of the squared Hilbert–Schmidt norms. The complementary weight tends to zero. This proves the claimed limit. Applying (11) and normalizing the leading terms proves Alice's part of (9). Bob's is identical.


## 3. Convexity on the Schmidt remainder

View a bipartite vector $X$ as a Hilbert–Schmidt coefficient matrix. For $\|X\|\le C t$, set

$$
 \mathcal S(X)=-(1-\|X\|^2)\log(1-\|X\|^2)
      -\sum_j s_j(X)^2\log s_j(X)^2 .
$$

This equals the entropy when $X$ is the separated remainder. We have the uniform bound

$$
 \mathcal S(\chi)-\mathcal S(\chi_*)
 \ \ge\ 2\operatorname{Re}\langle G,\chi-\chi_*\rangle+c L r^2.
 \tag{12}
$$

To see this first in finite dimension, the even scalar function $-x^2\log x^2$ has second derivative $-2\log x^2-6$ off zero, at least $2L$ for $|x|\le Ct$ and small $t$. Subtracting $Lx^2$ leaves a convex differentiable function on the whole interval. Use the Hermitian dilation and trace convexity as in §1 of the main paper. The first term of $\mathcal S$ has Hessian bounded uniformly on the ball. The resulting strong convexity inequality has linear term given by the derivative. In the Schmidt bases of $\chi_*$ the two derivatives combine into the coefficients $2\sqrt{\lambda_j}\log(w_*/\lambda_j)$, zero on the kernel. These are precisely $2G$, including its zero component on the leading product.

To pass to infinite dimension, compress both matrices to increasing finite-dimensional pairs of spaces containing the leading Schmidt vectors and successively more of the paired Schmidt basis vectors of $\chi_*$. Include unpaired basis directions as needed to exhaust the spaces. These compressions converge in Hilbert–Schmidt norm. The entropy sums converge by singular value convergence, domination of compressed singular values by the original ones, and monotonicity of $-x^2\log x^2$ on the small interval. Both entropies are finite. The gradients of the compressed reference converge to $2G$ in norm by the geometric estimate of §1, with the normalization weight tending to $w_*$. Thus (12) holds with no dimension dependence.

## 4. Absorbing the unbounded quadratic

Let $\Delta=\Psi-\Psi_*$ and $\epsilon=e^{-c_0/t}$ using a positive constant allowed in (9). By that estimate and $|\sqrt w-\sqrt{w_*}|\le C t r$,

$$
 \|\Delta\|^2\le C(r^2+\epsilon).
$$

Since $G$ is orthogonal on each side to the leading Schmidt vector of the reference,

$$
 |\langle G,\sqrt w\,u v-\sqrt{w_*}\,u_*v_*\rangle|
 \le\|G\|\|u-u_*\|\|v-v_*\|\le C tL(r^2+\epsilon).
$$

On the other hand (8) and equality of the physical covariances yield

$$
 2\operatorname{Re}\langle G,\Delta\rangle
   =-\langle\Delta,D\Delta\rangle .
$$

All these quadratic forms are finite. In fact for each physical quadrature $R$ the spectral measure in $\Delta$ is dominated by four times that in the prescribed marginal, by the squared triangle inequality. This is a fixed centered Gaussian measure up to the factor four. Split its second moment at $R^2=M$. There are constants independent of $M\ge1$ and small $t$ such that

$$
 \|R\Delta\|^2\le M\|\Delta\|^2+C e^{-cM}.
$$

Apply Cauchy–Schwarz to the quadratic terms and the coefficient bound (8). Combining with (12) gives

$$
 \mathcal S(\chi)-\mathcal S(\chi_*)
 \ge c_1 L r^2-C tL\big[(M+1)(r^2+\epsilon)+e^{-c_2 M}\big].
$$

Choose $M=\delta/t$ for a fixed sufficiently small $\delta>0$. The coefficient of $r^2$ is nonnegative for small $t$, and the remaining loss is at most $C'e^{-c'/t}$, absorbing logarithmic factors by decreasing $c'$. This estimate is uniform over the chosen competitors. Taking the infimum and converting to bits proves (7).

The convexity used here concerns the small Schmidt remainder in Hilbert–Schmidt norm. The leading product factors were compared separately. In particular (7) requires neither a global convexity assertion for pure-state entropy nor a bound on the number of Schmidt coefficients.

## Background

- [Fuchs and Caves, *Mathematical Techniques for Quantum Communication Theory*](https://arxiv.org/abs/quant-ph/9604001) gives background on the measurement characterization of fidelity used in §2. The argument above includes the compression and the weighted comparison needed here.
- [Weedbrook et al., *Gaussian Quantum Information*](https://arxiv.org/abs/1110.3234) reviews covariance conventions, thermal states and pure Gaussian decompositions.
- See [the main paper](paper.md) for the conjecture, previous partial results and the explicit common asymptotic formula.
