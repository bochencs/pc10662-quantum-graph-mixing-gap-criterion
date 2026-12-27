# PC-10662. Testing the absolute gap by weighted returns

This note is a partial result on PC-10662. Section 1 gives a trace-based test that applies to any finite mixing stochastic matrix \(F\) by restating the spectral-gap condition through weighted closed-walk return sums \(R_h = \operatorname{tr}(F^h)-1\) up to length \(h\) of order \(B/g_B\) with tolerance \(512^{-2(2B-1)}\); it is not a structural criterion directly in terms of graph topology and local vertex scattering probabilities, and the general criterion across metric quantum graphs in regimes (a)–(c) remains open. Sections 2–4 compute exact gap rates for specific explicit families (cycles joined at one high-degree Kirchhoff hub, and a sparse degree-4 de Bruijn-type nonexpander with chosen scattering), rather than regimes (a)–(c) in general.

* At a Kirchhoff vertex of degree \(D\) joined to deterministic corridors of lengths \(m\) and \(m+1\) as in §2,
  \[
  g_B\asymp\min\{1/(Dm),\,D/m^3\},\qquad B=D(2m+1)/4.
  \]
* On a sparse nonexpander of maximum degree four with \(B=2^{m-1}\), nearly deterministic transmission at every vertex can give \(g_B=1-r^{1/m}\), where the maximal transition probability is \((1+r)/2\).
* On the same sparse graph, perfect transmission on order \(B^{1-\gamma}\) selected vertex ends, \(0<\gamma<1\), is compatible with a gap bounded below. A larger set of order \(B/(\log B)^2\) gives gap of order \(\log\log B/\log B\) in our construction. The rate follows from the total transmission parameter on a specified collection of words.

All lengths that count steps below count individual bonds. Physical lengths can be arbitrary positive rationally independent numbers.

## 1. A universal criterion and rate

Pair the \(2B\) ends by their bond involution \(J\). Denote by \(s(e',e)\) the probability of leaving a vertex through end \(e'\) on arriving through end \(e\), with value zero between distinct vertices. A step starting at end \(e\) has transition probability \(s(e',Je)\) to \(e'\). Form the weighted excess of rooted closed walks of length \(h\)
\[
 R_h=\sum_{e_0,\ldots,e_{h-1}}
 \prod_{i=0}^{h-1}s(e_{i+1},Je_i)-1,\qquad e_h=e_0 .
 \tag{1}
\]
This sum uses only the pairing and local probabilities. Equivalently, start one unit of mass in turn on each end, propagate by the local rule, and sum the masses returning to their own starting ends.

Let \(n=2B-1\) and \(K=512\). At each dyadic scale \(q=1,2,4,\ldots\) test whether
\[
 |R_{qj}|\le K^{-2n}\qquad(n\le j<2n).
 \tag{2}
\]
Write \(Q\) for the first passing scale. Then
\[
 \boxed{\quad
 \frac{1-K^{-1/2}}{Q}\le g_B\le\frac{2\log(2K^2)}{Q}.
 \quad}
 \tag{3}
\]
In particular the gap stays bounded below exactly when a single fixed scale \(q\) satisfies (2) for all sufficiently large graphs. For closing gaps, (3) determines the rate up to universal constants. Only \(n\) scalar return sums per scale enter the test. There is no restriction on degree, on local contraction factors, or on the lengths of deterministic stretches.

To handle eigenvalue cancellations we use a power-sum lower bound from Turán's theory of power sums (P. Turán, *On a New Method of Analysis and Its Applications*, 1984): Turán's second theorem with unit coefficients applied to the powers \(n\) through \(2n-1\) yields the stronger classical bound \(\max_{n\le j<2n}|p_j| \ge 2(n/(8e(2n-1)))^n\). For completeness, we include below an elementary self-contained proof of the weaker bound \(K^{-n}\) (\(K=512\)), which suffices for (3). Suppose \(z_i\), \(1\le i\le n\), lie in the closed unit disk and one equals 1. Put \(p_j=\sum_i z_i^j\). Then
\[
 M=\max_{n\le j<2n}|p_j|\ \ge K^{-n}.
 \tag{4}
\]
Indeed let \(P(z)=\prod_i(z-z_i)=\sum_{j=0}^n a_j z^{n-j}\) and
\[
 G(z)=P(z)\sum_i\frac{z_i^n}{z-z_i}.
\]
The coefficient of \(z^{n-1-h}\) in \(G\) is \(\sum_{j=0}^h a_jp_{n+h-j}\) for \(0\le h<n\), by expansion at infinity. Its modulus is at most \(2^n M\). Hence \(|G(z)|\le6^n M\) on \(|z|\le3/2\).

Some radius \(s\in[1/4,1/2]\) satisfies \(|P(z)|\ge(8e)^{-n}\) everywhere on \(|z-1|=s\). To see this, average \(\sum_i\log|s-|z_i-1||\) over that interval. Each summand has average at least \(-\log(8e)\), attained when the singularity lies at the midpoint, by direct integration. Apply the reverse triangle inequality on the chosen circle.

The normalized contour integral of \(G(z)/(z^n P(z))\) around this circle counts the enclosed \(z_i\) with multiplicity. The origin lies outside, and each summand enclosed contributes residue one. Thus the count is at least one and at most \((96e)^n M\). This proves (4), including repeated points.

For the classical transition matrix \(F\), the sum (1) is \(\operatorname{tr}F^h-1\). Thus \(R_h=\sum_{i=1}^n\lambda_i^h\) for the nonstationary eigenvalues with algebraic multiplicities, including in the presence of Jordan blocks. Put \(\rho=1-g_B\). For \(\rho>0\) choose \(|\lambda_*|=\rho\) and apply (4) to \(z_i=(\lambda_i/\lambda_*)^q\). We obtain
\[
 K^{-n}\rho^{2nq}\ \le\ \max_{n\le j<2n}|R_{qj}|
 \ \le\ n \rho^{nq}.
 \tag{5}
\]
Both bounds also hold when \(\rho=0\). A passing scale therefore satisfies \(qg_B\ge1-\rho^q\ge1-K^{-1/2}\). Every scale with \(qg_B\ge\log(2K^2)\) passes, since \(n\le2^n\). This proves (3) and the fixed-scale equivalence. The separation between the two scale bounds permits changing the threshold in (2) by a constant factor if approximate return sums are used.

## 2. A high-degree Kirchhoff hub and deterministic corridors

Take \(D\ge8\) divisible by four and an integer \(m\ge1\). Attach \(D/4\) cycles of \(m\) bonds and \(D/4\) cycles of \(m+1\) bonds, all disjoint except at a common vertex of degree \(D\). Use standard Kirchhoff scattering everywhere. The degree-two vertices transmit deterministically. At the hub the real symmetric orthogonal matrix \(2\Pi_D-I\), with \(\Pi_D\) uniform averaging, gives the probability matrix
\[
 S=(1-2\delta)I+2\delta\Pi_D,\qquad \delta=2/D.
\]
The reflection probability tends to one as \(D\to\infty\). The chain is irreducible since \(S\) is positive, and aperiodic since both cycle lengths occur.

Let \(x\) be the outgoing hub amplitudes of a classical eigenvector with eigenvalue \(\lambda\ne0\). On a cycle of \(j\) bonds the next arrival at the hub is at its other end after \(j\) steps. Denote this swap by \(P\), and let \(\Lambda\) have diagonal entries \(\lambda^j\) according to cycle length. The outgoing eigenvector equation is \(x=S\Lambda^{-1}P x\). Equivalently, for \(v=\Lambda^{-1}P x\),
\[
 \Lambda v=P S v .
 \tag{6}
\]
Conversely (6) determines the full eigenvector by propagation, so no nonzero eigenvalues are lost.

On the vectors summing to zero within each length class, (6) gives \(\lambda^j=\pm(1-2\delta)\) on the two swap parities that occur. In particular the negative parity occurs for \(j=m+1\), and these modes have smallest gap of order \(\delta/m\). On vectors constant in each class the equation becomes
\[
 \lambda^m x_1=(1-\delta)x_1+\delta x_2,\qquad
 \lambda^{m+1}x_2=\delta x_1+(1-\delta)x_2 .
 \tag{7}
\]
Here \(x_1,x_2\) stand for the two values of \(v\). We claim
\[
 g_B\asymp\min\{\delta/m,\,1/(\delta m^3)\}.
 \tag{8}
\]

For the lower bound take a solution of (7) other than the stationary one and normalize \(|x_1|^2+|x_2|^2=1\). Write \(h=1-|\lambda|\). The loss in squared norm gives
\[
 2\delta(1-\delta)|x_1-x_2|^2
 =(1-|\lambda|^{2m})|x_1|^2+(1-|\lambda|^{2m+2})|x_2|^2
 \le 2(m+1)h .
 \tag{9}
\]
If \(h\ge c_0\delta/m\) the required lower bound follows. Otherwise choose \(c_0\) small enough that \(|x_1-x_2|\le1/10\). Both moduli exceed \(1/2\). From (7), \(|\lambda^j-1|\le 2\delta |x_1-x_2|\) for \(j=m,m+1\), so \(|\lambda-1|\le 8\delta |x_1-x_2|\). On the other hand \(m|\lambda-1|\ge c_1>0\). Indeed, adding (7) and dividing by \(\lambda-1\) gives
\[
 (1+\cdots+\lambda^{m-1})x_1+(1+\cdots+\lambda^m)x_2=0 .
\]
For \(m|\lambda-1|<1/10\) each normalized geometric sum differs from one by at most \(1/10\). Cancellation is then impossible since \(|x_1|>1/2\) and \(|x_2-x_1|\le1/10\). Combining these inequalities with (9) gives \(h\gtrsim1/(\delta m^3)\).

For the upper bound the swap modes suffice if \(m\delta\) is bounded by a fixed large constant. Otherwise put
\[
 \lambda=\exp((2\pi i+z)/(m+1/2)).
\]
The determinant in (7) becomes
\[
 (e^z-1)^2+2\delta(e^z-1)
 -2(1-\delta)e^z\left(\cosh\frac{2\pi i+z}{2m+1}-1\right).
 \tag{10}
\]
On \(|z|\le1\) its difference from \(2\delta z\) is bounded by \(C(|z|^2+m^{-2})\) for an absolute \(C\). Choose \(A>2C+1\), then take \(m\delta\) sufficiently large. On \(|z|=A/(\delta m^2)\) the error is strictly smaller than \(2\delta|z|\). Rouché's theorem gives a zero inside. It yields \(\lambda\ne1\) and \(1-|\lambda|\lesssim1/(\delta m^3)\), proving (8).

Thus even within Kirchhoff families with growing degree, the gap depends on the corridor lengths. For \(D\gtrsim m\) it has order \(1/B\). For \(D=o(m)\) it has order \(D/m^3\), or \(D^4/B^3\). The second scale comes from a nonreal root of (10).

## 3. A sparse nonexpander with tunable transmission

Let \(m\ge3\) be odd and \(d=m-1\). Label the \(2B=2^m\) ends by binary words of length \(m\). On any word, let \(w^*\) denote reversal followed by bitwise complementation. Pair ends by \(Jw=w^*\), which has no fixed points since \(m\) is odd. Use vertices \([y]=\{y,y^*\}\) indexed by length-\(d\) words modulo this involution. An end lies at the vertex of its length-\(d\) prefix. Degrees are two or four. Each word gives an oriented edge from the class of its prefix to the class of its suffix, so shifting and appending arbitrary bits proves connectivity.

At the vertex \([y]\) choose \(0\le r_y=r_{y^*}\le1\). The walk shifts the word and updates its initial bit by a noisy copy,
\[
 F e_{iy}=\sum_{j=0}^1 \left(r_y{\bf1}_{j=i}+(1-r_y)/2\right)e_{yj},
 \qquad i=0,1.
 \tag{11}
\]
Indeed the incoming end is \(y^*(1-i)\). With \(\alpha=\sqrt{(1-r_y)/2}\), \(\beta=\sqrt{(1+r_y)/2}\), take
\[
 C_y=\begin{pmatrix}\alpha&\beta\\\beta&-\alpha\end{pmatrix}.
\]
At a degree-two vertex use \(C_y\). At a degree-four vertex use
\(\left(\begin{smallmatrix}0&C_y\\ C_y&0\end{smallmatrix}\right)\) in the two prefix blocks. These real symmetric orthogonal matrices give exactly (11). For \(r_y=1\) all incoming ends at that vertex transmit to a distinct outgoing end with probability one. All the real symmetric orthogonal scattering matrices in this note can be implemented by imposing Neumann conditions on their positive eigenspaces and Dirichlet conditions on their negative eigenspaces. They are wavenumber-independent and time-reversal-invariant.

The underlying graphs are not uniform expanders. With stationary degree weights the simple random walk edge pair is the pair of prefix and suffix classes of a uniform word. The function
\[
 f([y])=\sum_{a=1}^d b_a(-1)^{y_a},\qquad b_a=\sin(2\pi a/m)
\]
is well defined since \(b_{m-a}=-b_a\), and has mean zero. Its simple random walk Rayleigh quotient is
\[
 \frac{\sum_{a=1}^{d-1} b_ab_{a+1}}{\sum_{a=1}^d b_a^2}
 =\cos(2\pi/m).
\]
The simple random walk gap is at most \(O(m^{-2})\).

If all \(r_y=r<1\), after \(m\) steps each original bit has passed once through the same binary channel. Thus
\[
 F^m=(rI_2+(1-r)\Pi_2)^{\otimes m},\qquad g_B=1-r^{1/m}.
\]
The chain is mixing. When \(r=0\) the gap equals one. When \(r\uparrow1\), every incoming end has a transmission probability tending to one and \(g_B\sim(1-r)/m\). Even strictly positive noise allows arbitrary closing rates by the choice \(r=(1-g_B)^m\).

## 4. Many perfectly transmitting vertices with a nonvanishing gap

A different choice on the same graphs gives a structural test involving the number and locations of exceptional vertices. Choose a set \(\mathcal C\) of length-\(d\) words, closed under \(y\mapsto y^*\), starting with 0 and ending with 1. Require that no nonempty proper suffix of any member be a prefix of any member, including itself. Set \(r_y=0\) off \(\mathcal C\), and put
\[
 A=2^{-d}\sum_{y\in\mathcal C} r_y .
\]
For \(0<A\le1/4\), the nonzero eigenvalues on the mean-zero space are exactly the roots, with multiplicities, of
\[
 \lambda^m=A(1-\lambda).
 \tag{12}
\]
Consequently
\[
 1-(2A)^{1/m}\ \le g_B\le\ 1-A^{1/m},\qquad
 g_B\asymp \min\{1,\log(1/A)/m\}.
 \tag{13}
\]
These estimates imply mixing. The case \(A=0\) gives gap one.

To prove (12), write \(F_0\) for the walk with \(r_y=0\) everywhere. Its \(m\)-th power vanishes on the mean-zero space. Define \(u_y=e_{0y}-e_{1y}\), \(v_y=e_{y0}-e_{y1}\), and let \(U,V\) have these columns for \(y\in\mathcal C\). Equation (11) says
\[
 F=F_0+\tfrac12 V\operatorname{diag}(r_y)U^{\mathsf T}.
\]
For \(z,y\in\mathcal C\) the entry \(u_z^{\mathsf T}F_0^t v_y\) vanishes for \(0\le t<m-2\). A nonzero entry would require the suffix of \(y\) of length \(m-2-t\) to equal the prefix of \(z\) of that length. At \(t=m-2\), only the last bit of \(y\) and the appended bit survive. The last bit of \(y\) is 1 and the first bit of \(z\) is 0, giving \(-2^{-(m-2)}\). At \(t=m-1\) only the appended bit survives, giving \(2\cdot 2^{-(m-1)}\). Therefore on the mean-zero space, for \(\lambda\ne0\),
\[
 U^{\mathsf T}(\lambda I-F_0)^{-1}V
 =2^{-(m-2)}\lambda^{-m}(1-\lambda)\mathbf 1\mathbf 1^{\mathsf T}.
\]
The determinant identity \(\det(I-XY)=\det(I-YX)\) now gives the characteristic polynomial on this space as
\(\lambda^{2^m-1-m}(\lambda^m-A(1-\lambda))\). Its roots have modulus at most one since \(F\) is stochastic. The product of the moduli of the \(m\) roots of (12) equals \(A\), and every such root satisfies \(|\lambda|^m\le2A\). This proves (13).

For explicit large sets take \(s=\lceil\log_2(8d)\rceil\) and use all words \(0^s w 1^s\) where \(w\) starts with 1, ends with 0, and contains no run of \(s\) equal bits. Take \(d\) large enough that \(|w|=d-2s>2\). The set is closed under reversal and complementation together. Proper suffixes of length at most \(s\) consist of ones, and longer proper suffixes cannot start with \(s\) zeros. The required exclusion follows. Among words \(w\) with the two fixed end bits, the union bound excludes at most \(2d\,2^{-s}\) of the fraction of words, for large \(d\). Indeed any specified length-\(s\) window then meets at most one fixed bit. There are therefore \(\Theta(2^d/d^2)\) such contexts.

Taking \(r_y=1\) on this set gives \(\Theta(B/(\log B)^2)\) perfectly transmitting ends and gap \(\Theta(\log\log B/\log B)\). Alternatively choose a union of involution orbits of total size \(\Theta(B^{1-\gamma})\) for any fixed \(0<\gamma<1\). This is possible since orbits have size at most two. With \(r_y=1\) on the chosen set and zero elsewhere, (13) gives \(g_B\to 1-2^{-\gamma}>0\). These examples allow eigenvalue \(-1\) in local probability blocks throughout. Neither a uniform local contraction nor expansion of the simple random walk is necessary.
