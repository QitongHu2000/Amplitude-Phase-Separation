# Finite query budgets for Fig. 4

The two input oracles are controlled block encodings of the square root of the dissipative matrix and of the coherent matrix, normalized by their respective norm bounds. A query and its adjoint cost one call each. Preparation gates, comparators, clock arithmetic and synthesis of oracle-independent phase angles are outside the matrix-query model. The plotted numbers are upper bounds on expected calls for specified circuits. MATLAB evaluates the finite core propagators and error certificates on the three-dimensional Bloch model.

## State accuracy and segment grids

We retain the normalized initial magnetization proportional to $(1,0.15,0.70)^\top$, $\Omega=(0.50,0.80,1.10)^\top$ and $T_1=0.2$ from the multiscale case in Fig. 3. Thus $A_1=\mathrm{diag}(T_2^{-1},T_2^{-1},5)$ and $A_2=iK_\Omega$. The transverse rate ranges from $10$ to $10^4$, so the two matrices do not commute. The largest time is $0.1$, giving $A_{2,\max}t\le 0.1\sqrt{2.10}<\log 2$. A single amplitude-driven segment suffices at every point.

At $\varepsilon=10^{-4}$, panels (a) and (b) sample the same 31 values of $A_{1,\max}t=t/T_2$ from $1$ to $10^3$. Panel (a) varies $t$ with $T_2=10^{-4}$. Panel (b) varies $T_2^{-1}$ with $t=0.1$. Its first point is the original Bloch case used throughout panel (c), which varies only the precision. Its last point is the final time in panel (a).

All three scans use the same norm-ratio bound $G=4$, checked against the dense exponential at each point. In the formulas below write $e=\varepsilon/(8G)$. The file `aps_resource_scan.m` records the smallest segment order meeting each theorem's tail bound. Its `first_core_M` column also records the first tested order that passes the normalized-state error on the chosen grid with exact internal factors. The circuit budget uses the certified order. The dashed curve in panel (a) uses the order $M=5$ certified at $t=0.1$ throughout the scan. This is also the order in panel (b). At equal $A_{1,\max}t$, the phase-driven budgets in these panels agree, as do the amplitude-driven budgets at fixed order.

For the phase-driven construction, use Appendix B.1 of the manuscript with $N_t=\max(1,\lceil12 A_{\max}t\rceil)$. The Poisson tail on one segment must be at most $e/(16N_t)$. The grid size is the first power of two at least $16N_t/e$. Binary powering of the Euler increment evaluates the finite grid without materializing its history register. Projection of the order blocks gives the segment. We accumulate increments relative to the identity to retain precision on fine grids. Some low-order trial outputs are smaller than the least positive floating-point number. For the diagnostic `first_core_M` alone, normalize the trial vector after each segment by a positive factor. This preserves the final direction. At the certified order, compute the unnormalized vector separately for the norm estimates and both error certificates. The diagnostic neither sets the polynomial degree nor proves a minimum query cost.

For amplitude-driven APS, set $N_t=1+\lfloor A_{2,\max}t/\log 2\rfloor$, $t'=t/N_t$ and $e'=e/N_t$. Choose the Dyson order and grid as in Lemma C.1, using the Bloch identity $\|[A_1,A_2]\|=|T_2^{-1}-T_1^{-1}|\sqrt{\Omega_x^2+\Omega_y^2}$. This is available from the model parameters. For arbitrary black boxes use a known upper bound, for instance $2A_{1,\max}A_{2,\max}$. The segment contains at most $M+1$ Gaussian factors and $M$ coherent matrix insertions. The data record a dyadic grid size exceeding the required lower bound. The Gaussian-node and insertion-time registers are accessed coherently.

## Finite Gaussian polynomial

For a factor of duration at most $t'$, let $b=A_{1,\max}t'$ and let $z$ be the allowed operator error. In the APS calculation $z=e'/[6(2M+1)]$. The cutoff is $R=2\sqrt{\log[128/(6z)]}$. Take the first power of two at least $128R^2(1+R+\sqrt b)/(6z)$, with a minimum of two nodes. Here and in the source, the node count is a power of two. The symmetric midpoint nodes reduce the Gaussian average of opposite phases to the cosine of the controlled Hermitian signal with evolution time $S=R\sqrt b$. The omitted mass is at most $e^{-R^2/4}$. The Lipschitz midpoint error for the unnormalized numerator and denominator is bounded using $R/2+\sqrt b$, as in Appendix C.1.2, Lemma C.2, Eqs. (C7)–(C8).

Use the first even Taylor degree $d$ satisfying $S^{d+2}/(d+2)!\le z/8$. Divide the polynomial by $1+z/8$ to keep it bounded by one on the signal interval. Taylor's remainder and this rescaling contribute at most $z/4$. Together with truncation and quadrature, the factor error is at most $z$. Applying this real even polynomial by singular value transformation costs $d$ square-root queries. The degree and query bound assume exact oracle-independent phase rotations. Figures 2 and 3 instead evaluate the normalized 100-node Gaussian directly at $R=8$ for every physical gap.

## A bounded inverse polynomial with an explicit degree

Suppose the clock matrix is encoded with normalization $\beta$ and the signal singular values are at least $a$. We use $(\beta,a)=(6,1/(240N_t))$ for the phase grid and $(3,1/(12N_t))$ for the coarse amplitude clock, both within the manuscript's singular-value bounds.

Choose the smallest odd $n\ge2/a$, set $c=1/(2n)$, and take the smallest positive odd $k\ge8\log[1/(\beta aN_te)]$. Define

$$
y(x)=1-\left(\frac{\sin(n\arcsin x)}{nx}\right)^2,
\qquad
p(x)=\frac{c}{x}\sum_{j=(k+1)/2}^k {k\choose j}y(x)^j[1-y(x)]^{k-j}.
$$

The removable values at zero are $y(0)=p(0)=0$. Since $n$ is odd, $y$ is an even polynomial of degree $2(n-1)$, and $p$ is odd of degree $2(n-1)k-1$. The sine ratio is the mean of the $n$ unit complex numbers with phases $(n-1-2j)\arcsin x$, for $0\le j<n$. Applying $1-\cos v\le v^2/2$ to the squared modulus gives
$0\le y(x)\le (n^2-1)(\arcsin x)^2/3\le n^2x^2$.
The binomial majority probability is at most $\min(1,2y)$ by Markov's inequality. Consequently $|p(x)|\le\sqrt2cn<1$ on the entire signal interval. For $|x|\ge a$, $y\ge3/4$, and Hoeffding's inequality bounds the probability of missing the majority by $e^{-k/8}$.

Singular value transformation of the adjoint clock encoding implements the inverse orientation. Preparing and projecting the two uniform clock states gives output normalization $C=1/(\beta cN_t)$. The inverse-polynomial error after rescaling is at most $e^{-k/8}/(\beta aN_t)\le e$. Each clock call costs at most four square-root and two coherent-matrix queries for the explicit two-branch phase grid scheduling. Each branch uses two square-root calls to form the dissipative matrix and one coherent-matrix call. The amplitude clock uses at most $(M+1)d$ square-root and $M$ coherent calls per clock query. Here $n=480N_t+1$ for the phase construction and $n=24N_t+1$ for the amplitude construction. Thus $C=160+1/(3N_t)$ and $C=16+2/(3N_t)$, respectively. The latter is $50/3$ at $N_t=1$. The theoretical existence bounds with normalizations 160 and 8 use other inverse-polynomial choices. These choices are sufficient finite constructions. Their constants affect method comparisons. The code evaluates the amplitude clock polynomial on the singular values of the small coarse clock as an independent check. The polynomial-degree accounting uses [Gilyén et al., Quantum singular value transformation](https://arxiv.org/abs/1806.01838).

## Normalization and final amplification

The segment-product error bound before clock inversion is at most $(e/8)\exp(e/8)$ for the phase construction and $e\exp(1/8)$ for amplitude-driven APS. Add the rescaled inverse-polynomial error to obtain the uniform propagator error $E$. On the test input the success amplitude is at least $(1/G-E)/C$. Take $J=\lceil C/(1/G-E)\rceil$ and draw the number of Grover iterations uniformly from zero through $J-1$. The mean number of solver/adjoint calls in a trial is $J$. If the raw success probability is $p=\sin^2\theta\le1/2$, the mean success probability is $1/2-\sin(4J\theta)/(4J\sin2\theta)\ge1/4$. The plotted budget uses at most $4J$ solver calls in expectation. All the chosen normalizations give $p\le1/2$.

MATLAB compares the normalized finite core to the normalized dense reference. It also bounds the error of the implemented output on this input by twice the actual norm ratio times the sum of the unnormalized core residual and the remaining implementation allowance. For amplitude-driven APS, telescoping the Gaussian replacements contributes at most $2N_t(M+1)z\exp(1/4)$ to this allowance. Both the input-specific certificate and the independent uniform bound $2GE$ must pass at every point.

## Lie–Trotter comparator

Panel (c) uses $L=\max(1,\lceil t^2\|[A_1,A_2]\|/(2e)\rceil)$ steps. Each factor receives tolerance $z=e/(2L)$. A dissipative factor uses the same Gaussian rule. For a coherent factor, split the normalized evolution time into $s$ equal pieces of length $u\le\log 2$. The degree $j$ of the exponential Taylor sum satisfies $e^u u^{j+1}/(j+1)!\le z/(4s)$. Pad the LCU to normalization two using cancelling identity branches. One oblivious-amplification step transforms the Taylor sum $P$ into $3P/2-PP^\dagger P/2$. If $P$ is within $z/(4s)$ of the exact unitary, the transformed block is within $z/s$, by the triangle inequality on its three-factor product. This costs $3sj$ coherent queries per factor. Contractivity and telescoping give total propagator error at most $2e$. Pad the final product to normalization two for the same randomized final amplification. The splitting reference uses compensated powering of the exact factors.

## Reproducing the tables

The CSV contains the exact decimal integer `NA` and the binary address width `NA_bits`. Entries with `NA=0` do not call the Gaussian rule. Read `NA` as text or an arbitrary-precision integer. The largest count is $2^{75}$ and the finite budget charges a coherent controlled polynomial, without enumerating the nodes. The simulation evaluates small matrices, the polynomial degrees and the error allowances. It does not allocate a $2^{75}$-element array. The MAT file retains exactly representable powers of two and the original numerical table.

Run `addpath('code'); run_numerics; verify_numerics(false)` in MATLAB from the repository root. The summary CSV uses the final 11 points of each time and dissipation series and the endpoints of each 13-point tolerance scan. Comparisons apply to these implementations. The curves give sufficient budgets and carry no lower-bound interpretation.
