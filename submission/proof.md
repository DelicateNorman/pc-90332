# Beating the 81% two-copy Gaussification benchmark

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90332 / Partial solution / 18 December 2026

## 1. Result

For the exact input, target and allowed operations in [1], we prove
$$
 \boxed{\displaystyle
 P_G^{(2)}\!\left(\rho,\operatorname{arctanh}(1/2),\sqrt{47/1728}\right)
 \ \ge\ \frac{1681}{2025}=0.83012345679\ldots\ >\ \frac{81}{100}.}
$$
Here $\rho$ projects onto $(2|00\rangle+|11\rangle)/\sqrt5$, and the target $|t\rangle$ has coefficients $t_n=\sqrt3\,2^{-n-1}$ on $|n,n\rangle$. Our conditional state $\tau$ satisfies
$$
 0.164834 < \tfrac12\|\tau-|t\rangle\langle t|\|_1
 <0.164835 <\sqrt{47/1728}.
$$
This settles the strict-improvement question but does not determine the exact optimum. The 50:50 splitters are retained. What is beaten is **direct vacuum projection on both discarded ports** after those splitters, as in the two-copy benchmark [1,2]. Instead, test only a fraction of each port for vacuum. Homodyne the rest, and use both outcomes to choose phases before displacing the retained modes. We use no squeezing.

The output in [1] is averaged over accepted transcripts, not required to pass separately on each. This distinction is essential to the construction. We use Gaussian measurements in the spirit of [3,4] but with feedback and a finite-copy trace-distance certificate rather than a convergence argument.


## 2. Optical circuit

Let $R(s)=\exp(is\hat n)$ and $D(a)=\exp(a\hat a^\dagger-a\hat a)$ for real $a$. Each side locally mixes its two inputs on a balanced splitter with first output proportional to their sum and second to their difference (same convention on both sides). Retain the first as the signal. On the second, use a vacuum ancilla and another splitter: transmit with **amplitude** $\sqrt b$, where $b=1/3$, and project the reflected tap onto vacuum. Abort immediately upon a nonvacuum result; proceed only on joint vacuum success. This multiplies the transmitted amplitudes in level $n$ by $b^{n/2}$ by the binomial expansion.

Write $|ij;kl\rangle$ for signal occupations $i,j$ and transmitted occupations $k,l$, ordered Alice then Bob within each pair. The successful (unnormalized) state is
$$
 \begin{aligned}
 |\chi\rangle={}&(0.8|00\rangle+0.4|11\rangle+0.1|22\rangle)|00\rangle\\
 &+0.4 b|00;11\rangle+0.1 b^2|00;22\rangle\\
 &-0.1 b (|20;02\rangle+|02;20\rangle).
 \end{aligned} \tag{1}
$$
Indeed the two single-pair terms sum to a pair on the signals plus one on the other ports, with coefficient $0.4$ each before tapping. Each local $|11\rangle$ from the double-pair term goes to $(|20\rangle-|02\rangle)/\sqrt2$. Thus
$$
 p=\langle\chi|\chi\rangle=0.81+0.18b^2+0.01b^4=(0.9+0.1b^2)^2=1681/2025 .
$$
The setting $b=0$ gives back the benchmark at this point. All following outcomes are accepted.

1. Homodyne the transmitted ports in orthogonal quadratures with results $X,Y$ in vacuum standard deviations. Choose signs so the bras divided by their vacuum amplitudes are $h_n(X)$ and $i^n h_n(Y)$, where $h_0=1$, $h_1(s)=s$, $h_2(s)=(s^2-1)/\sqrt2$. Equivalently Bob applies $R(\pi/2)$ before an ordinary position measurement. Exchange the two numbers.
2. Put $\beta=11/100$, $\theta=\beta XY$ and $\gamma=(\pi/2)\mathbf1_{\{Y^2<X^2\}}$. Apply $R(\theta/2+\gamma)$ at Alice and $R(\theta/2-\gamma)$ at Bob.
3. Apply $D(a)$ locally on both signals with $a=23/100$. Finally apply $R(s)$ and $R(-s)$ respectively for a shared uniform $s\in[0,2\pi)$ and forget the records. One extra vacuum heterodyne supplies a uniform angle by rotational symmetry. Section 5 also permits a grid of just 19 phases.

Thus this is a finite circuit with Gaussian ancillas, local Gaussian unitaries, vacuum success branches and Gaussian measurements with measurable classical feedforward. There is no reuse of failures or postselection at isolated homodyne values. In particular, nonlinear classical functions of the reported real numbers require no nonlinear optical gate.

## 3. A four-column reduction

The final phase average removes coherence between distinct photon-number differences. The target lives in the difference-zero subspace. Off that subspace $|t\rangle\langle t|-\tau$ is nonpositive. On the whole space it has trace zero and at most one strictly positive eigenvalue, as it is nonpositive on $|t\rangle^\perp$. Consequently its largest positive eigenvalue equals the trace distance; all that is needed is the compression of $\tau$ to difference zero **without renormalizing the block**.

Put $L=X^2-1$, $H=Y^2-1$. Under the reference measure of two independent standard normals, (1) gives homodyne amplitudes on $00,11,22,20,02$ of
$$
 C=0.8+0.4 i bXY-b^2 LH/20,\quad
 0.4,\quad 0.1,\quad k H,\quad -k L,\qquad k=b/(10\sqrt2).
$$
These vectors are unnormalized; their squared norms supply the outcome density relative to that reference. Both rotated $20$ and $02$ pick up the same factor $e^{i\theta}\operatorname{sign}(Y^2-X^2)$ away from a null set. They have the same response on the equal-number output after equal displacements, so their amplitudes combine into $k|Y^2-X^2|e^{i\theta}$. This is the purpose of the comparison in step 2.


Let $d_{nj}=\langle n|D(a)|j\rangle$, all real, and define
$$
 T_{n,:}=(d_{n0}^2,d_{n1}^2,d_{n2}^2,d_{n0}d_{n2}),\qquad
 f=(C,0.4e^{i\theta},0.1e^{2i\theta},k|Y^2-X^2|e^{i\theta})^T.
$$
The compressed output is $T M T^T$, $M=G/p$, $G=\mathbb E[ff^\dagger]$. For $x=a^2$,
$$
 d_{n0}=e^{-x/2}a^n/\sqrt{n!},\qquad
 \frac{d_{n1}}{d_{n0}}=\frac{n-x}{a},\qquad
 \frac{d_{n2}}{d_{n0}}=\frac{n(n-1)-2nx+x^2}{\sqrt2\,x}.
$$
These follow from the coherent-state expansion and $D(a)\hat a^\dagger D(a)^\dagger=\hat a^\dagger-a$.

**Integrals.** Let $v(u)=1/(1+u^2)$, $\phi(u)=\sqrt{v(u)}$, and $m(u)=4v(u)/\pi$. Then
$$
 \mathbb E[e^{-iuXY}]=\phi(u),\qquad
 \mathbb E[|Y^2-X^2|e^{-iuXY}]=m(u).
$$
The first identity follows by conditioning on $X$. For the second take independent normals $U=(X+Y)/\sqrt2$, $V=(X-Y)/\sqrt2$: the absolute factor becomes $2|UV|$, while $XY=(U^2-V^2)/2$. Integrate using $\mathbb E[|U|e^{-iuU^2/2}]=\sqrt{2/\pi}/(1+iu)$.


For $F=\phi$ or $m$, insertion of $iXY$ gives $-F'$, and insertion of $LH$ gives $-F''-jvF+F$, where $j=2$ or $4$, respectively. Indeed $LH=X^2Y^2-X^2-Y^2+1$, and the extra $U^2+V^2$ multiplies the factored integrals by $jv$ by Gaussian integration. Hence, with $v=v(u)$,
$$
 \begin{aligned}
 A(u)&=\mathbb E[C e^{-iuXY}]
 =\phi(u)\big[0.8+0.4buv-b^2u^2(u^2-2)v^2/20\big],\\
 B(u)&=\mathbb E[C|Y^2-X^2|e^{-iuXY}]\\
 &=m(u)\big[0.8+0.8buv-b^2(1-2v-8u^2v^2)/20\big].
 \end{aligned}
$$
The resulting real symmetric matrix is specified by its upper triangle:
$$
 G=\begin{pmatrix}
 0.64+0.16b^2+0.01b^4&0.4 A(\beta)&0.1 A(2\beta)&k B(\beta)\\
 *&0.16&0.04\phi(\beta)&0.4 k m(0)\\
 *&*&0.01&0.1 k m(\beta)\\
 *&*&*&4k^2
 \end{pmatrix}. \tag{2}
$$


## 4. Certifying the full distance

Here are reproducible scalar inequalities instead of an unbounded matrix diagonalization. Use
$$
 q=(0.683735,0.431780,0.608750,0.019306)^T,\quad z=Mq,\quad
 h=0.164835,\qquad e=t-Tz .
$$
For any unit vector $y$ in the equal-number space, Cauchy-Schwarz on a direct sum gives
$$
 |\langle t,y\rangle|^2\le
 \big(q^T M q+\|e\|^2/h\big)
 \big(y^\dagger T M T^T y+h\big).
$$
Indeed take the two vectors $(M^{1/2}q,e/\sqrt h)$ and $(M^{1/2}T^Ty,\sqrt h\,y)$; $M$ is positive semidefinite by construction. It suffices to make the first factor strictly less than one. The choice of $q$ just approximates $T^T(hI+TMT^T)^{-1}t$; no quality assumption on this approximation is required.

Use indices $0\le n<16$ and subscript $<$ for restriction to them. For $j=0,1,2$ put $\ell_j=1-\sum_{n<16}d_{nj}^2$. Unitarity and the bound of the 2-norm by the 1-norm give tail norms of the first three columns of $T$ at most $\ell_j$. For the last column use Cauchy-Schwarz to obtain $\sqrt{\ell_0\ell_2}$. With $z$ indexed from zero and all entries positive, set
$$
 R=2^{-16}+\sum_{j=0}^2 z_j\ell_j+z_3\sqrt{\ell_0\ell_2}.
$$
The first term is exactly the target tail norm. The following inequalities are certified in check.py:
$$
 \begin{aligned}
 0&\le \ell_j<10^{-23},\qquad R<0.000015259,\\
 q^T z+(\|e_<\|^2+R^2)/h&<0.9999995,\\
 \frac{(t_<^Te_<)^2-w^TMw}{\|e_<\|^2}&>0.164834,\qquad w=T_<^T e_< .
 \end{aligned} \tag{3}
$$
The second line bounds the first factor from above. The third line is the Rayleigh quotient at the finite vector $e_<$ extended by zeros, so is a lower bound on the distance. Together these prove the stated interval.

All displayed finite decimals in the protocol and the trial certificate are exact. The companion script uses rational arithmetic rounded outwards to multiples of $10^{-40}$, with square roots enclosed by integer square roots on the squared grid. It bounds $\pi$ by Machin's identity $16\arctan(1/5)-4\arctan(1/239)$ (verify by angle addition), using partial sums of 33 and 34 terms, and $e^{-x}$ by partial sums of 21 and 22 terms. Both series are alternating with decreasing amplitudes. As controls, reversing the extra relative rotation rule changes the signs of only the off-diagonal entries in the last row/column of (2); omitting the product phase sets $\beta=0$. Recomputing the last quotient of (3) gives lower bounds above $0.16638$ and $0.16717$, respectively. Both controls fail the specified tolerance.


## 5. Finite phase grid and independent diagnostic

Instead of a continuous final angle, use a uniform choice among $2\pi j/19$, $0\le j<19$ (for example, bin the auxiliary heterodyne angle). On levels $0$ through $9$ of both modes the photon-number differences lie in $[-9,9]$, all distinct modulo 19. The two averages therefore agree on this compression. Before displacement each signal has support in levels $0,1,2$. For the displaced state the chance of leaving the cutoff on either side is at most
$$
 2\sum_{j=0}^2\left(1-\sum_{n<10}d_{nj}^2\right)<1.6\cdot10^{-13},
$$
by the union bound and bounding the norm of each compressed positive tail effect by its trace. The phase shifts preserve this probability. Each averaged state lies within $4\cdot10^{-7}$ in trace distance of their common normalized compression: project and renormalize a purification, whose overlap with the original is the square root of the retained probability, then trace out the purifying system. Thus the grid version has distance below $0.164835+8\cdot10^{-7}$, also sufficient. The cutoff is never a physical operation.

As a numerical check, optics.py builds both splitters with the matrix exponentials of [1], contracts the measurement bras directly, and integrates separately on the quadrants of the rotated coordinates. It then uses a matrix exponential for displacement and the proposal's trace-distance routine with an exact target-tail coordinate. At local cutoffs 7, 9 and 13 the normalized compressed outputs give $0.1648344514$ to ten decimal places. The accompanying JSON is the numerical cutoff-9 diagnostic for the program in [1]. That program checks state consistency, not Gaussian implementability. Neither this numerical integration nor the diagnostic is needed for (3).

## Sources

1. Q. Qian, [PC-90332 proposal and revised instance](https://github.com/OpenRSI-Foundation/physics-commons/issues/2940) and [pinned program](https://github.com/QingyunQian/OpenProblemHunter/blob/0bb166bb4312419223c05d2d06c7d1ff554c19b1/proposals/gaussian-processing-nongaussian-entanglement/verify.py).
2. D. E. Browne, J. Eisert, S. Scheel and M. B. Plenio, [Driving non-Gaussian to Gaussian states with linear optics](https://arxiv.org/abs/quant-ph/0211173), §II, Eqs. (4)–(6).
3. E. T. Campbell and J. Eisert, [Gaussification and Entanglement Distillation of Continuous-Variable Systems: A Unifying Picture](https://arxiv.org/abs/1107.1406), Gaussian measurements and postselection.
4. E. T. Campbell, M. G. Genoni and J. Eisert, [Continuous-variable entanglement distillation and non-commutative central limit theorems](https://arxiv.org/abs/1211.5483), protocol tradeoffs.
