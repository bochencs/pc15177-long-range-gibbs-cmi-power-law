# Power-law conditional mutual information for high-temperature quantum Gibbs marginals

## 1. Statement

Let \(\Lambda\) be a finite spin system in a graph metric. Suppose each site dimension \(d_x\) is at most \(d\), and \(H=\sum_Z h_Z\) has terms on at most \(k\) sites, \(k\ge 1\). Assume
\[
 \sup_x\sum_{Z\ni x}\|h_Z\|\le J_0,\qquad
 \sup_x\sum_{\substack{Z\ni x\\\operatorname{diam} Z\ge R}}\|h_Z\|
                 \le J R^{-\alpha}\qquad(R\ge1)
 \tag{1}
\]
with \(\alpha>0\). Take Hermitian parts termwise and drop scalar terms with empty support. Write
\[
 L=\max(1,J_0,J),\qquad M=1+(d^2-1)\sqrt d,\qquad
 q=2e k L M^k\beta .
\]
Use natural logarithms and the state \(\rho=e^{-\beta H}/\operatorname{Tr}e^{-\beta H}\).

**Theorem (PC-15177).** If \(0<q\le 1/4\), any disjoint regions \(A,B,C\subseteq\Lambda\), including those with nonempty exterior, satisfy
\[
 I(A:C\mid B)_\rho
 =S(AB)+S(BC)-S(B)-S(ABC)
 \le K(\beta)\min(|A|,|C|)\operatorname{dist}(A,C)^{-\alpha}.
 \tag{2}
\]
When \(A,C\) are nonempty the estimate holds at every positive graph distance. Empty endpoints have zero conditional mutual information. One may take
\[
 K(\beta)=2\log d
       \left(\sum_{n\ge1} n^{\alpha+2}q^n\right)
       \left(\sum_{m\ge1}m^{\alpha+1}2^{1-m}\right).
 \tag{3}
\]
There is no degree or volume growth condition on the graph.

The proof uses the classical preparation and conditional-information contraction of Kim, Yang and Lee [1, Sections 3 and 5]. Their Theorem 2 treats finite range. We give the details of the adaptation. We differentiate a scalar connected expansion in one site functional to obtain centered local resampling rules directly. We estimate row tails twice, first for the supports of those rules and then for powers of the influence matrix. In each estimate a long displacement forces one constituent step to be long. This retains the exponent in (1) even if the corresponding absolute moment diverges.

## 2. A finite classical representation

At a site of dimension \(a>1\) choose a Hilbert–Schmidt orthonormal basis \(F_j\), \(1\le j\le D=a^2-1\), of the real space of traceless Hermitian matrices. With the uniform probability \(\nu_x\) on \(s=(j,\epsilon)\), \(\epsilon=\pm1\), set
\[
 \sigma_x(s)=(I+\epsilon F_j)/a,\qquad
 f_{x,s}(T)=\operatorname{Tr}(T)/a+\epsilon D\operatorname{Tr}(F_jT).
\]
The matrices are states since \(\|F_j\|\le1\). The complex-linear functionals are Hermitian, take value one at the identity and have norm at most \(M\), by \(\|F_j\|_1\le\sqrt a\). Their mean \(f_{x,0}\) is normalized trace. Expansion in the orthogonal basis gives
\[
 \mathbb E_{\nu_x}\sigma_x(s) f_{x,s}(T)=T/a.
\]
At dimension one use a single label, its unique state, and normalized trace.

For a label configuration \(s\) write \(f_s=\bigotimes_x f_{x,s_x}\), \(\nu=\bigotimes_x\nu_x\), and \(Z_s=f_s(e^{-\beta H})\). Tensoring the identity above gives
\[
 \frac{e^{-\beta H}}{\prod_x d_x}
  =\mathbb E_\nu\left[Z_s\bigotimes_x\sigma_x(s_x)\right].
 \tag{4}
\]
We will show \(Z_s>0\). This will give the classical probability law \(\pi(s)=\nu(s)Z_s/\mathbb E_\nu Z_s\) preparing \(\rho\) by independent local channels. The same positivity will hold with any single functional replaced by its mean.

## 3. Connected expansion and a one-site derivative

Let \(f\) be one of these product functionals. On operators supported in \(U\) its norm is at most \(M^{|U|}\), by multiplicativity of the trace norm of its representing matrix. For an ordered list of interaction supports \(Z_1,\ldots,Z_n\), repetitions allowed, use the overlap graph \(G\) on \([n]\) with \(i\sim j\) when \(Z_i\cap Z_j\ne\varnothing\), \(i\ne j\). For a subset \(S\subseteq[n]\), let \(m_f(S)\) be \(f\) of the average of the products of the \(h_{Z_i}\), \(i\in S\), over all orders, with \(m_f(\varnothing)=1\). Put
\[
 \kappa_f([n])=\sum_{\mathcal P}
   (-1)^{|\mathcal P|-1}(|\mathcal P|-1)!
         \prod_{S\in\mathcal P}m_f(S),
\]
where the sum is over set partitions. The formal Taylor series at zero is
\[
 \log f(e^{-\beta H})=
 \sum_{n\ge1}\frac{(-\beta)^n}{n!}\sum_{Z_1,\ldots,Z_n}\kappa_f([n]).
 \tag{5}
\]
Indeed, summing the symmetrized moments over ordered lists gives the same coefficients as the exponential series, and the partition formula is the coefficient rule for its scalar logarithm. The orders act on labeled positions even when supports repeat.

Write \(\tau(G)\) for the number of spanning trees, with \(\tau(G)=1\) for a singleton. Then
\[
 |\kappa_f([n])|\le 2^{n-1}\tau(G) M^{kn}\prod_i\|h_{Z_i}\|.
 \tag{6}
\]
If, at just one site \(x\), we use \(f_{x,0}+v(f_{x,s_x}-f_{x,0})\), then the derivative of \(\kappa_f\) at \(v=0\) has the same bound multiplied by \(2n\). It vanishes unless \(x\in\bigcup_i Z_i\), and has mean zero under \(\nu_x\) with the other labels fixed.

Here is a proof of both bounds. The moment \(m_f(S)\) factors over the connected components of \(G[S]\), since their operators commute, their supports are disjoint and their induced internal orders are independent uniform orders. Regroup the partitions in \(\kappa_f\) by the resulting partition into connected parts. For a given connected partition with \(l\) parts form the simple graph \(D\) on those parts by joining any two with an overlap edge between them. The scalar coefficient of the product of the part moments is
\[
 \sum_{E\subseteq E(D):\,([l],E)\text{ connected}}(-1)^{|E|}.
\]
In fact, it is the coefficient of the linear term of the chromatic polynomial of \(D\). Grouping proper colorings by color classes gives the partition coefficient above, since each color class must be independent and the falling factorial of length \(b\) has linear coefficient \((-1)^{b-1}(b-1)!\). Inclusion–exclusion on edges gives the displayed sum.

The absolute value is bounded by \(\tau(D)\). Order the edges and use Kruskal's algorithm on each connected subgraph. For a fixed output tree, optional additional edges are exactly those later than every edge on their path in that tree. Their alternating sum has magnitude at most one. For each connected part, choose an internal spanning tree. For each edge of a tree of \(D\), choose a witnessing edge of \(G\) between the parts. These choices give a spanning tree of \(G\) with a subset of edges marked for cutting. Conversely the marked tree determines the parts and all choices. Thus the summed absolute coefficients are at most \(2^{n-1}\tau(G)\). The product of moment bounds gives (6). Differentiating a product replaces one site functional by a difference of norm at most \(2M\) in at most \(n\) possible moments. The difference has zero mean. This proves the derivative assertions.

### Rooted estimates

For \(n\ge1\) and a fixed \(x\), restrict the ordered lists in (5) to those touching \(x\). Using (6), their total absolute contribution is bounded by
\[
 \frac{\beta^n}{n!}\, 2^{n-1} M^{kn}\,
                n^{n-1} L(kL)^{n-1}\ \le\ \frac{q^n}{2kn}.
 \tag{7}
\]
Indeed there are \(n\) choices of a root containing \(x\) and \(n^{n-2}\) labeled trees for \(n\ge2\), with one rooted tree at \(n=1\). For each child the sum of norms of terms intersecting its parent is at most \(kL\), and the root costs at most \(L\). Sum from the leaves using these uniform estimates. The last step uses \(n!\ge(n/e)^n\).

If the union of the supports has diameter at least \(R>0\), at least one support has diameter at least \(R/n\). Indeed every contributing overlap graph is connected, and a chain of intersecting sets connects any two points of the union. Mark one such support, in at most \(n\) ways. Its root or child estimate gains a factor \((n/R)^\alpha\) by (1), also valid when \(R/n<1\) by the unrestricted bound. Thus (7) on these lists gains the factor \(n^{1+\alpha}R^{-\alpha}\). These are cumulative tail estimates.

Summing (7) over all possible \(x\) gives absolute convergence of (5) in each finite volume throughout \(|q|<1\). Its exponential agrees there with \(f(e^{-\beta H})\) by equality near zero and analyticity. The coefficients are real for real \(\beta\) since the symmetrized products are Hermitian. This proves the required positivity.

## 4. Exact resampling with power-law influence tails

For a fixed \(x\), use the parameter \(v\) of Section 3, keeping the labels elsewhere fixed. Denote the corresponding scalar partition function by \(Z(v)\). Then \(Z(0)=\mathbb E_{\nu_x}Z_s\), \(Z(1)=Z_s\), and
\[
 \frac{\pi(s_x\mid s_{\Lambda\setminus\{x\}})}{\nu_x(s_x)}-1
 =\frac{Z'(0)}{Z(0)}=\left.\partial_v\log Z(v)\right|_{v=0}.
 \tag{8}
\]
The differentiated series (5) represents (8) by the derivative estimate and (7). More explicitly, multiplication of that series by \(Z(0)\) gives \(Z'(0)\) as a formal series in \(\beta\), hence as analytic functions for \(|q|<1\).

Index its terms by the nonempty ordered lists \(\gamma\) touching \(x\), including the factor \((-\beta)^n/n!\) in each term \(D_{x,\gamma}\). We may omit disconnected lists. Put \(U_\gamma=\bigcup_{i=1}^n Z_i\). Each term is real, depends only on the labels in \(U_\gamma\), and satisfies \(\mathbb E_{\nu_x}D_{x,\gamma}=0\) pointwise in the other labels. For \(\lambda_{x,\gamma}=\|D_{x,\gamma}\|_\infty\), the differentiated bound (7) gives at order \(n\)
\[
 \sum_{|\gamma|=n}\lambda_{x,\gamma}\le q^n/k,\qquad
 \sum_{\substack{|\gamma|=n\\\operatorname{diam}U_\gamma\ge R}}
         \lambda_{x,\gamma}\le (q^n/k)n^{1+\alpha}R^{-\alpha}.
 \tag{9}
\]
The list length here counts interaction terms with multiplicity.

In (8) each nonzero term gives a probability kernel on the label at \(x\),
\[
 K_{x,\gamma}(s_x\mid s_{U_\gamma\setminus\{x\}})
 =\nu_x(s_x)\big(1+D_{x,\gamma}(s)/\lambda_{x,\gamma}\big).
\]
It is nonnegative and normalized by the mean-zero property. Thus one can resample \(s_x\) according to its conditional law by choosing this kernel with probability \(\lambda_{x,\gamma}\), or the independent kernel \(\nu_x\) with the remaining probability. The choices have label-independent weights. In particular they are unchanged if labels at sites other than \(x\) are pinned.

Define the nonnegative influence matrix
\[
 T_{xy}=\sum_{\gamma:\,y\in U_\gamma}\lambda_{x,\gamma}
          \quad(y\ne x),\qquad T_{xx}=0 .
\]
By \(|U_\gamma|\le kn\) and (9),
\[
 \sum_\gamma |U_\gamma|\lambda_{x,\gamma}
 \le\sum_{n\ge1} n q^n=\frac{q}{(1-q)^2}\le\frac49<\frac12,\qquad
 \sum_{y:\,\operatorname{dist}(x,y)\ge R}T_{xy}
 \le D_\alpha R^{-\alpha},\qquad
 D_\alpha=\sum_{n\ge1}n^{\alpha+2}q^n .
 \tag{10}
\]
The first estimate ensures that the remaining probability is positive and that every row of \(T\) sums to at most \(1/2\).

## 5. Conditional information and classical labels

We recall the contraction argument from [1, Section 5.2] in a form preserving the entire matrix of influences. Retain the classical register \(X_x\) of each label as well as the physical site \(H_x\). The joint state is the mixture with weights \(\pi(s)\) of the label projectors and the product states in (4). We also use the states obtained by conditioning on any fixed assignment of any subset of the labels. All assignments have positive probability.

Fix an endpoint site \(c\). For \(x\ne c\), let \(F_{xc}\) be the maximum of
\[
 I(H_c:X_x\mid H_B)
\]
over all such pinned states with \(c,x\) unpinned, and all \(B\subseteq\Lambda\setminus\{c\}\). In particular, \(B\) may contain \(x\). Put \(F_{cc}=2\log d\), which also bounds every one of the displayed quantities by the dimension of \(H_c\). Pinning \(c\) or \(x\) would give zero for \(x\ne c\).

We claim
\[
 F_{xc}\le\sum_y T_{xy}F_{yc}\qquad(x\ne c).
 \tag{11}
\]
First fix the pins on a set \(P\) and fix \(B\). Put \(B'=B\setminus\{x\}\). By the chain rule and strong subadditivity,
\[
 I(H_c:X_x\mid H_B)\le I(H_c:X_xH_x\mid H_{B'}).
\]
The state on the right is unchanged if we resample the unpinned label at \(x\) using Section 4 and prepare its physical site afresh. Adjoin a classical register recording the branch of this resampling. This can only increase the right side when the register is included with \(X_xH_x\). The branch is independent of \(H_cH_{B'}\). The chain rule therefore gives the weighted average of the branchwise conditional informations, with zero contribution from the independent branch. Using a countable branch set is harmless. One may group a tail into a single branch of conditional information at most \(2\log d\), then pass to the limit.

For branch \(\gamma\), put \(Y=U_\gamma\setminus(P\cup\{x\})\). This branch prepares \(X_x H_x\) by a channel on \(X_Y\) with the pinned labels inserted as constants. The input marginal on \(H_c H_{B'}X_Y\) is the original pinned marginal. Data processing bounds the branch contribution by \(I(H_c:X_Y\mid H_{B'})\) in that state. The classical registers are separate from the physical registers even if the site sets overlap. Expand \(X_Y\) by the chain rule, placing \(c\) last if present. Conditioning on earlier labels averages over additional pins. Hence this contribution is at most \(\sum_{y\in Y}F_{yc}\), including the bound \(2\log d\) for the possible final \(c\) term. Summing the branch weights proves (11).

Entrywise, \(F\le 2\log(d)\,I+TF\). Iteration and the uniform row contraction give
\[
 F\le 2\log(d)\sum_{m\ge0}T^m .
 \tag{12}
\]
The omitted remainder after \(m\) iterations has entries at most \(2^{1-m}\log d\).

## 6. Summing only one endpoint

A path of \(m\ge1\) steps from \(x\) to a site at distance at least \(R\) has a step of length at least \(R/m\). Mark its position and use (10) on that step. Each other step costs at most \(1/2\) after summing from the terminal vertex back to the root. Consequently
\[
 \sum_{c:\,\operatorname{dist}(x,c)\ge R}(T^m)_{xc}
 \le D_\alpha R^{-\alpha}\,m^{1+\alpha}2^{1-m}.
 \tag{13}
\]
This estimate avoids any count of sites on a metric sphere.

For any \(a\ne c\) and any conditioning sites avoiding these two endpoints, preparation of \(H_a\) from \(X_a\) and data processing give
\(I(H_a:H_c\mid H_{B'})\le F_{ac}\).
Apply the chain rule to both endpoint regions in (2). Each term has this form, with earlier endpoint sites added to the conditioning region. Thus
\[
 I(A:C\mid B)_\rho\le\sum_{a\in A,c\in C}F_{ac}
                 \le |A| K(\beta)\operatorname{dist}(A,C)^{-\alpha}
\]
by (12)–(13). Exchange \(A,C\) for the other estimate. The proof uses only the displayed marginals. If the distance is infinite, (13) applies for every finite \(R\), giving zero. This proves (2). \(\square\)

## Reference

[1] A. D. Kim, T. H. Yang and J. Y. Lee, *High-temperature Gibbs states are uniformly Markovian and trivial*, arXiv 2611.26626v1 (2026). The local preparation and contraction strategy come from their work. The proof above treats the cumulative power-law tail under (1).
