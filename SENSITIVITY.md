# Why subexponential precision can fail in PC-10662

This supplement uses the explicit scattering construction in PC-10663, §§1–3. It gives two families on identical graphs for which the absolute gaps tend to one and zero, respectively, although the local probabilities are indistinguishable within any prescribed subexponential error. In particular, the exponential precision appearing in the general return criterion has an intrinsic source.

Let \(b_B\ge0\) satisfy \(b_B=o(B)\). On the sequence \(B=N=4^{r+1}\) of one-vertex graphs from that construction, the families can be chosen so that
\[
 \max_j\sum_i|\widehat S_{ij}-\widehat S'_{ij}|\le e^{-b_B}
\]
and the weighted return sums differ by at most \(e^{-b_B}\) at all lengths bounded by any fixed power of \(B\), for sufficiently large \(B\). The two graphs may have exactly the same rationally independent physical lengths.

## Closing the shift

Use the notation of the construction, in particular \(L=3N/4\), \(\ell=L-1\), \(a=-2/(3N)\), \(b=-2/N\), \(A=\{1,\ldots,L\}\), \(R=A^c\) and \(u_i=e_i+a\mathbf 1_A+b\mathbf 1_R\). Replace (1) there by
\[
 S_0(\eta)=\Pi+p\sum_{i=2}^L u_{L+2-i}u_i^{\mathsf T}
                  +\eta u_1u_1^{\mathsf T},\qquad
 p=1-c/N,\quad 0\le\eta\le N^{-2}.
\]
The row sums remain one. The entries \(x,y,z,d,q,g\) of (2) in the construction acquire the respective increments
\[
 \eta \big((1+a)^2,\ a(1+a),\ b(1+a),\ a^2,\ ab,\ b^2\big).
\]
Use the modified entries in all subsequent formulas. The same asymptotics and positivity hold uniformly. The new equation (3) can be solved with \(c=c(\eta)\) obeying
\[
 c(\eta)\to 8/3,\qquad |c(\eta)-c(0)|=O(\sqrt N\,\eta).
 \tag{1}
\]
Indeed, for \(c\in[2,3]\), the function \(G=N^2(q-yz/(1-\sqrt x)^2)\) satisfies
\[
 G=c-8/3+O(N^{-1/2}),\quad
 \partial_cG=1+O(N^{-1}),\quad
 \partial_\eta G=O(\sqrt N).
\]
For the derivative bounds, \(x,y,z\asymp N^{-1}\) and their \(c\)-derivatives are \(O(N^{-2})\). Also \(N^2\partial_c q=1+O(N^{-1})\). The only growing contribution to \(\partial_\eta G\) arises from \(\partial_\eta\sqrt x=O(\sqrt N)\). The intermediate and mean value theorems give (1) and uniqueness in this interval.

Use the reflection, phase, and doubling construction unchanged, taking \(\phi\in(0,\pi)\). In particular the three-coordinate row identity \(\ell y+x+kz=1\) still holds and \(\ell^2d\to5/4\), \(M_{11}\to1/2\). The resulting real symmetric orthogonal scattering \(V(\eta)\) obeys
\[
 \|V(\eta)-V(0)\|_2=O(\sqrt N\,\eta).
 \tag{2}
\]
To see this, the quantities \(\sqrt x,\ell y,kz,\ell^2d\) all change by at most \(O(\sqrt N\,\eta)\) by (1) and the displayed increments. The reflection and the phase are smooth functions of these four variables near their limiting values, since \(\cos\phi\to0\). The embedding by orthonormal columns and the real doubling have uniformly bounded operator norms. This proves (2). For unit vectors \(v,w\), the inequality
\(\sum_i||v_i|^2-|w_i|^2|\le2\|v-w\|_2\)
gives the same bound in the induced column-sum norm for the matrix of probabilities and hence for the walk \(F(\eta)\).

The subspace spanned by the \(u_i\) in the equal-copy sector now carries the shift
\[
 u_i\mapsto p u_{i+1}\quad (i<L),\qquad u_L\mapsto\eta u_1.
\]
The other nonstationary blocks have norm \(O(N^{-1/2})\), by the same estimates as (6)–(7) in PC-10663. In particular both walks are mixing. The shift eigenvalues all have modulus
\[
 \rho_{\rm shift}=(\eta p^{L-1})^{1/L}.
\]
For \(\eta=0\) the gap tends to one. For \(\eta=e^{-b_N-\sqrt N}\), this modulus tends to one, dominates the other nonstationary blocks, and
\[
 g_B\sim \frac{b_N+\sqrt N}{L}\ \longrightarrow 0.
\]

Finally, the column-sum norms of powers of the walks are one. Telescoping the \(h\)-th powers and summing their diagonal entries bounds the difference in weighted returns by
\[
 2N h\,O(\sqrt N\,e^{-b_N-\sqrt N}) .
\]
For polynomially bounded \(h\) this is \(o(e^{-b_N})\), as claimed. Thus graph data specified only to absolute accuracy \(e^{-o(B)}\) cannot in general distinguish a uniform gap from a closing gap. This is a statement about absolute data uncertainty. Exact symbolic data or additional structure may allow simpler criteria.
