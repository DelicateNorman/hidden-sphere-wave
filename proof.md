# A hidden motion of ten equal spheres

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*Equal contributions. Construction and lower bounds for review.*

## 1. Finite boxes and the infinite crystal

Can a crystal of equal spheres pass strict jamming tests in **every** periodic supercell yet admit a motion at an incommensurate wave vector? Klatt et al. [1, Proposition 2, Appendix A and Section VI] give a ten-disk example in the plane and explicitly leave the three-dimensional case open.

**Result for review.** We construct such a three-dimensional packing with ten equal spheres per primitive cell. The packing is saturated. Apart from translations the only phases admitting a contact-preserving wave to first order are
$$
 (1,w,1),\qquad w+w^{-1}=1-\frac{4\sqrt5}{5}.
$$
These two phases are not of finite order. A random phase turns the wave into a jointly stationary motion and there is even a finite nonoverlapping path.

![The ten columns and their heights.](stack.png)

The projection uses the contact pattern of the planar example in [1] but changes both the coordinates and the lengths. The two levels of columns lock the vertical motions without destroying a horizontal wave.

**Open question.** What is the least primitive population $N$ for such a saturated packing with an incommensurate mode? We show $3\le N\le10$. Section 2 specifies the tests.

\newpage

## 2. Tests and notation

Work in $\mathbb R^3$ with minimum center distance one. Saturation means that every point has distance **strictly less** than one from a center. A periodic packing has a full translation lattice $L$, meaning all its translational periods. Count centers modulo $L$, with representatives $p_i$.

For every finite-index sublattice $L'\subseteq L$, allow a real $L'$-periodic velocity $v$ on the centers and a constant real symmetric matrix $S$ with $\mathrm{tr}\,S\le0$. For each contact from $x$ to $y$ let $D=y-x$ and require
$$
 D\cdot(v_y-v_x)+D^t S D\ge0. \tag{1}
$$
The first test is that all such motions have $S=0$ and constant $v$. Skew parts give a global infinitesimal rotation and are already removed. This is strict jamming to first order for every cell, in the setting of [1,2].

The second test asks for a character $\chi:L\to S^1$ with infinite image and complex amplitudes $u_i$, not all zero, such that
$$
 (p_j+\ell-p_i)\cdot(\chi(\ell)u_j-u_i)=0 \tag{2}
$$
for every contact from $p_i$ to $p_j+\ell$. The dot product is bilinear. The field in cell $\ell$ is $\chi(\ell)u_i$. This gives an exact zero of the contact rigidity matrix, not just a sequence of small singular values. We minimize the population over packings satisfying saturation and **both** tests.

The first test is on all finite cells, not just rectangular repetitions. The second is sufficient to violate translation-invariant strict jamming as in [1]. The minimum here refers specifically to the wave criterion, without needing a converse for general stationary velocities. We do not impose a density target or optimize over mixtures of radii.

\newpage

## 3. Two elementary tools

**Stress.** Choose one representative of each unoriented contact orbit, and give the contacts positive periodic weights $\lambda_e$. Suppose the vector sums of weighted outward contact vectors vanish at each site and
$$
 \sum_e \lambda_e D_e D_e^t = I. \tag{3}
$$
Summing the left sides of (1) with these weights in a supercell cancels the velocities. It gives the index times $\mathrm{tr}\,S\le0$. All the opening rates must therefore vanish. This is the compression-positive convention; [2, (4.6)] uses the opposite sign.

**Finite Fourier decomposition.** Average those equalities over the finite group $L/L'$. This gives the primitive system with strain and the mean velocities of each site. If the primitive system permits only translations, $S=0$. The remaining modes are characters of that finite abelian group. Each nontrivial character therefore has finite order and must obey (2). Conversely any finite-order nontrivial character with a nonzero solution of (2) yields a forbidden real periodic motion by taking a real or imaginary part. Thus it is enough to check the primitive system with strain and exclude all such characters.

Strictness in this sense also excludes continuous finite motions in any fixed supercell, with volume nonincreasing from its original value. To see this, suppose distinct feasible packings tend to the given one. Match the finitely many sites and period basis locally, remove translation, and apply the polar decomposition to remove the rotation of the cell deformation. Write the resulting motion as $x\mapsto(I+S)x+v_x$ with symmetric $S$ and periodic $v$ of mean zero. Divide $(S,v)$ by its norm and take a convergent subsequence. The determinant and squared-distance constraints give (1) and the trace condition in the limit. A nonzero normalized limit contradicts the first test. This local argument is for each fixed finite cell and need not be uniform in its size.

\newpage

## 4. Exact centers

Use auxiliary horizontal coordinates $(x,Y)$ with physical position $(x,\sqrt2 Y)$. Put
$$
 g=\sqrt5,\qquad d=\frac{5+4g}{22},\qquad f=\frac{5g-2}{22},
 \qquad A=1+4d,\quad B=\frac{1+g}{2}.
$$
The horizontal periods are $(A,0)$ and $(0,B)$ in auxiliary coordinates. The first five columns are
$$
 \begin{array}{c|ccccc}
 i&0&1&2&3&4\\ \hline
 x_i&1/2-d&0&1/2&1&1/2+d\\
 Y_i&1/2+f&0&1/2&0&1/2+f
 \end{array}
$$
and the next five are
$$
 (x_{i+5},Y_{i+5})=(x_i+A/2,\,1/2+2f-Y_i),\qquad 0\le i<5.
$$
For $c=(0,0,1,0,0,1,1,0,1,1)$ the centers are precisely
$$
 (x_i+nA,\sqrt2(Y_i+mB),c_i/2+k),\qquad n,m,k\in\mathbb Z. \tag{4}
$$
The rectangular cell has volume $\sqrt2 AB$. The projections are distinct modulo the two periods.

**Primitivity.** A period must send the projection of column 1 at the origin to some column $i$. For each projected translation $(x_i,Y_i)$ add it to all ten positions and test equality modulo $(A,B)$ with the list. Only $i=1$ maps the list to itself. In these coordinates each original pair differs by less than a period in each coordinate and $|x_i|<A, |Y_i|<B$, so shifts by at most two periods in each direction suffice. Once the horizontal shift is a period, the vertical shift must be integral. The exact comparison is in **geometry.py**.

\newpage

## 5. Contact list and saturation

For distinct types $i<j$ write $ij[n,m]$ for a link from column $i$ to column $j$ shifted horizontally by $(nA,mB)$. Omit $[0,0]$. In order from index 0 through 21 the links are
$$
 \begin{array}{llll}
 01[0,1]&02&08[-1,0]&09[-1,0]\\
 12&13&18[-1,-1]&19[-1,0]\\
 23&24&34[0,-1]&35\\
 36[0,-1]&45&46&56[0,-1]\\
 57&67&68&78\\
 79&89[0,1]
 \end{array}
$$
Let $x=x_j+nA-x_i$, $Y=Y_j+mB-Y_i$. Each link satisfies
$$
 x^2+2Y^2+(c_j-c_i)^2/4=1 .
$$
All other choices with $n,m\in\{-1,0,1\}$ give values above 1.29. Larger shifts are excluded by the coordinate spans and period lengths. Each same-color link gives one horizontal contact. Each of the 16 opposite-color links gives two contacts, of vertical differences $\pm1/2$. Add one vertical contact per column; the total is $6+32+10=48$. There are no other unit distances, and no overlaps.

**Cover.** Divide the horizontal rectangle into $14\times14$ equal boxes. Each box center lies within $2/3$ of a projected column. To check, take the floors of both auxiliary coordinates times $10^5$ for centers and projected columns (including neighbor cells). Increase each absolute integer difference by one, square, weight by 1 and 2 respectively, and add. The largest minimum over the boxes is $4383176419<(4/9)10^{10}$. Each box has physical half diagonal below $1/6$. Every point is thus within $5/6$ horizontally of a column and within $1/2$ vertically of one of its centers. Since $25/36+1/4<1$, the packing is saturated.

\newpage

## 6. Pressure and primitive rigidity

Give the 22 links the following weights, in the order of Section 5. Read $(a,b)$ as $(a+bg)/660$.
$$
 \begin{array}{rrrr}
 (45,3)&(185,-49)&(175,-57)&(0,22)\\
(-145,93)&(1335,-549)&(-1365,657)&(100,-8)\\
(-145,93)&(185,-49)&(45,3)&(100,-8)\\
(-1365,657)&(0,22)&(175,-57)&(45,3)\\
(110,0)&(-20,50)&(1245,-525)&(-20,50)\\
(110,0)&(45,3)
 \end{array}
$$
Each is positive. For each opposite-color link split its weight equally between its two contacts. The horizontal balances and horizontal block of (3) can be checked before splitting. Namely, for each link use the row acting by
$$
 x(U_j-U_i)+Y(V_j-V_i)+x^2 a+xY b+2Y^2 c.
$$
The horizontal velocity is $(U_i,V_i/\sqrt2)$; $(a,b,c)$ stand for $(S_{11},2\sqrt2 S_{12},S_{22})$. The weighted row sum is $a+c$ and the rank of this $22\times23$ system is 21. These exact checks use only $\mathbb Q(g)$. Equivalently the weights can be recovered by prescribing the sum and fixing the weight of link 20 to $1/6$ (zero-based indices).

Splitting cancels vertical forces at each site and both mixed stress entries. The vertical load already supplied is
$$
 h=\tfrac14\sum_{c_i\ne c_j}\lambda_{ij}
   =-8/11+59g/110\ \in(0,1).
$$
Give each vertical contact weight $(1-h)/10$. This proves (3). Direct assembly in **full.py** also checks the balances and rank 33 of the $48\times36$ contact matrix including the six strain entries. Its only null vectors are translations, since these already have dimension three. Thus the primitive test holds.

\newpage

## 7. Which waves survive the lift?

Use phase $(z^{-1},w,t)$ on the three periods, all of unit modulus. We consider the homogeneous contact equations at fixed lattice. Points in a column already touch vertically.

**When $t\ne1$.** The vertical contact forces the vertical velocity amplitude at every site to be zero. For an opposite-color link, subtract its two contact equations. The target phases differ by a factor $t$ while the source is the same. Thus the target horizontal amplitude has zero dot product with the projected link direction. The same holds at the source by substitution. At each column the incident opposite-color directions span the plane, so all velocities vanish.

**When $t=1$.** The difference of the two contact equations now says that the vertical velocities coincide across that link, including the horizontal phase. In the infinite projection the subgraph of opposite-color links is connected. In detail, attach to site 0 the label $(0,0)$ and propagate integer cell labels along an arbitrary spanning tree, adding the shifts of Section 5 on forward traversal and subtracting them on backward traversal. For each remaining edge, the predicted and actual labels differ by a cycle shift. The shifts generate $\mathbb Z^2$: the tree in **geometry.py** gives the nonzero differences $(0,\pm1)$ and $(1,0)$. Hence all translates are reached. Thus the vertical part is just a constant, zero unless $z=w=1$.

Taking the sum for each split pair leaves exactly the two-dimensional bar equations on the 22 links; same-color contacts give those equations directly. Conversely every such planar wave extends by zero vertical velocity, repeated up each column. This step is why aligned copies of the disk packing alone would not suffice: independent vertical slides and horizontal slip between layers would remain.

For reproducibility, the direction span check uses the two columns $(x,Y)$ of Section 5 for the opposite-color links incident to each site. Reversing directions or replacing $Y$ by $\sqrt2 Y$ does not affect these ranks.

\newpage

## 8. A finite polynomial certificate for all phases

The row on link $ij[n,m]$ is
$$
 z^{-n}w^{\max(m,0)}(x U_j+Y V_j)-
 w^{\max(-m,0)}(x U_i+Y V_i).
$$
We cleared a unit monomial when $m<0$; all $n$ are zero or $-1$. There are 13 rows with $n=m=0$. They are independent; call the matrix of the other nine rows $C$. Let $N_0$ be any basis matrix for the kernel of the 13 rows. It has size $20\times7$. A planar wave exists precisely when all 36 maximal minors of $C N_0$ vanish.

Here are exact small linear algebra checks in **bloch.py**. Discard zero determinants and remove the largest common monomial factor **within each remaining polynomial**, then divide by its leading coefficient. None of these operations changes a zero test on the torus. Put
$$
 q_0=1-4g/5,\qquad
 P(w)=(w-1)^2(w^2-q_0w+1).
$$

* There are 32 nonzero polynomials with 19 monomials in their combined support. Their coefficient matrix has rank 14, unchanged when adjoining the rows of $(z-1)^2$ and $P(w)$.
* At $z=1$ each polynomial is divisible by $P(w)$ in $\mathbb Q(g)[w]$.

Thus the common zero condition is **exactly** $z=1,\ P(w)=0$. In particular the minor calculation has no exceptional denominator depending on a phase. It only uses constant changes of basis and removal of monomials.

At the origin of phase space the only null vectors are translations by Section 6. At the two nontrivial points **full.py** independently obtains complex nullity one. It represents multiplication by $w$ in the basis $1,w$ by the matrix with rows $(0,-1)$ and $(1,q_0)$. The resulting $96\times60$ matrix over the real number field has rank 58. The quadratic has nonreal roots since $-2<q_0<2$.

\newpage

## 9. All finite cells versus a stationary motion

The two exceptional values of $w$ are not roots of unity. Otherwise $q_0=w+w^{-1}$ would be an algebraic integer, whereas its field norm in $\mathbb Q(g)$ is $1-16/5=-11/5$. This excludes every nontrivial finite character. Sections 3 and 6–8 now give strict jamming in every finite cell.

Choose either exceptional character and a nonzero vector of amplitudes $u_i$ for it. On site $i$ in cell $(n,m,k)$ prescribe the real velocity
$$
 v_{i,n,m,k}=\Re(e^{i\phi}w^m u_i).
$$
It is bounded and nonconstant; in fact powers of $w$ are dense on the unit circle. Each contact rate vanishes. For any contact, the displacement along the straight path with time parameter $\tau$ gives squared length
$$
 |D+\tau\Delta v|^2=1+\tau^2|\Delta v|^2\ge1 .
$$
By periodicity there is a uniform positive gap above one for noncontacts: in any bounded distance range only finitely many distances occur. A sufficiently small positive time interval therefore works simultaneously for all pairs, since all speeds are bounded.

Finally take a uniform random translation of the starting packing in its cell and an independent uniform $\phi$ modulo $2\pi$. Under a space translation, reducing the new origin back into the cell relabels the pattern by a lattice vector. Its only effect on the wave, apart from relabeling, is a constant phase shift conditional on the original origin. This preserves the uniform conditional phase. Thus the packing and motion are jointly translation invariant. The motion has a deterministic Lipschitz bound in time and no lattice deformation. It violates both the first-order and the finite stationary jamming tests of [1, Definition 1].

The example remains periodic at time zero. It does not address the separate question in [1] about random defects and density fluctuations.

\newpage

## 10. Fewer than three sites: counting and parity

With one site, if a nonzero amplitude $u$ works for an infinite character in (2), that character is one on every contact vector $D$ for which $D\cdot u\ne0$. Those vectors generate a subgroup of rank at most two: a full-rank subgroup would have finite index. An integer linear functional in lattice coordinates can be chosen nonzero and zero on the subgroup. Reducing a primitive such functional modulo two gives a nontrivial sign character that works for the same amplitude. This contradicts the first test.

Now suppose there are two sites, so the centers are $L$ and $p+L$ with $2p\notin L$ (otherwise $p$ is another period). Let $k$ be the number of pairs $\pm D$ of length one in $L$, and let $m$ be the number of unit vectors in $p+L$. Primitive contact inequalities, modulo translations, have nine variables: three relative velocities and six symmetric strain entries. The two copies of each same-site contact give identical rows. Including the trace condition leaves at most $k+m+1$ distinct inequalities. To cut out only the origin,
$$
 k+m\ge9.
$$
Indeed nine or fewer homogeneous inequalities in nine variables cannot suffice: a deficient system leaves a kernel, while for a square invertible system prescribe all strict signs. This counts the trace inequality separately.

Two vectors in $p+L$ of length one cannot belong to the same class modulo $2L$ unless equal. Their midpoint would be in the coset and have length below one. Hence $m\le8$.

More generally two unit coset vectors $a,b$ with $a-b\equiv h\pmod{2L}$ for a unit lattice vector $h$ satisfy $a-b=\pm h$. Indeed $(a+b\pm h)/2$ are in the coset; adding their squared lengths shows $|a-b|\le1$. Also a unit lattice vector representing the class of $h$ must be $\pm h$, by taking half the sum and difference and using minimum distance in $L$.

\newpage

## 11. Large cross-contact counts

There is a cross contact, otherwise the two orbits can slide. Three independent unit lattice vectors are impossible. By successive nearest-integer rounding in their Gram–Schmidt coordinates, starting with the last, any point is within $\sqrt3/2$ of their sublattice: each orthogonal residual is at most half a Gram–Schmidt length, each length at most one. Apply this to $-p$. Hence the unit lattice vectors lie in a plane, where successive angular separations are at least $60^\circ$. Thus $1\le k\le3$, using $k+m\ge9$.

**If $m=8$**, pick a unit lattice vector $h$. All eight classes occur. They pair across the class of $h$; the two vectors of each pair differ by $\pm h$ by Section 10. Equal lengths force projections $\pm1/2$ along $h$. The four transverse projections therefore lie on a common circle of radius $\sqrt3/2$ and are distinct. Their differences belong to the planar lattice $L\cap h^\perp$ by taking the representatives with positive height. These projections span an affine plane, so this lattice has rank two.

The quadrilateral on that circle is empty of other points in the planar lattice translate: every other point in its convex hull has strictly smaller transverse norm and at height $1/2$ would violate the distance bound. Each triangle of three vertices hence has area half the lattice covolume. Indeed if its two edge vectors did not generate the planar lattice, a nonzero lattice representative in their half-open parallelogram, or its reflection in the parallelogram center, would lie in the triangle away from its vertices. Thus both diagonals bisect the area; equivalently their intersection bisects each diagonal (compare triangles with a common altitude). This parallelogram is centered at the circle center. With both heights present, the full set of eight vectors contains antipodes, forcing $2p\in L$, a contradiction.

\newpage

## 12. Seven and six cross contacts

If $m=7$, then $k\ge2$. Choose nonparallel unit lattice vectors $h_1,h_2$. Their classes modulo $2L$ are nonzero and distinct, hence independent over the two-element field. The eight coset classes break into two squares under their shifts. One square is full; the other contains three points. Along each present edge the difference is $\pm h_i$.

The three-point square has a vertex with two neighbors $a+u,a+v$, where $a$ is the vertex and $u,v$ are signed choices of $h_1,h_2$. In the full square, the four sides close with opposite edges parallel, so it is a parallelogram inscribed in a circle and $h_1\perp h_2$. Then $|a+u+v|^2=|a+u|^2+|a+v|^2-|a|^2=1$. This supplies the eighth point, already excluded.

Finally let $m=6$, so $k=3$. The six lattice directions form a regular hexagon; choose unit $h_1,h_2$ at $60^\circ$ so $h_1-h_2$ is the third direction. As above, the classes split into two squares. Within either square **every** pair of occupied classes differs by a unit class, including across a diagonal. Hence their vectors differ by one of the six planar directions. There can be at most three such pairwise equidistant points in a plane. Both squares are therefore triangles, each of side one, each parallel to the plane of the lattice directions.

Within each triangle the three unit vectors have fixed normal coordinate, of magnitude $\sqrt{2/3}$ since the projected circumradius is $1/\sqrt3$. They span three-space. This case need not contradict primitivity. Instead it rules out the required mode, as shown next.

\newpage

## 13. Why the two triangles cannot hide a wave

Write $U,V$ for the two amplitudes. The same-orbit contacts enforce
$$
 (\chi(h)-1) h\cdot U=(\chi(h)-1) h\cdot V=0
$$
for each of the three directions. If $\chi$ is nontrivial on any of them, it is nontrivial on at least two by the relation $h_3=h_1-h_2$. Both amplitudes must then be normal to the plane. Since no cross contact has zero normal component, (2) forces
$$
 U=\chi(\ell)V\qquad\text{for all cross vectors }p+\ell.
$$
For a nonzero wave neither amplitude can now vanish. All six phases must coincide. But differences in one triangle already include all three unit directions up to sign. This contradicts nontriviality on one of them.

Otherwise $\chi$ kills the three directions. It is constant on the three shifts within each triangle. Applying (2) and using their span gives $U=\chi(\ell)V$ for each triangle. Again the six phases must coincide. Thus $\chi$ kills the subgroup generated by the unit lattice vectors and all differences of cross vectors.

If the character has infinite image, that subgroup has rank less than three. As in Section 10 there exists a nontrivial finite sign character $\psi$ trivial on it. For any nonzero real vector $V'$ take $U'=\psi(\ell_0)V'$ for one cross shift $\ell_0$. This is a periodic flex with nontrivial phase, violating the first test. This excludes the final case with two sites.

No saturation assumption entered the lower bound. A smaller example than (4) would have to have at least three sites even if saturation were dropped. The argument neither classifies crystals with larger populations nor asserts uniqueness of the ten-site example.

\newpage

## 14. Reproduction and scope

The finite computations use integer arithmetic and $\mathbb Q(\sqrt5)$; the physical factor $\sqrt2$ is handled by rescaling the second velocity and the appropriate shear columns. See the guide for commands.

The direct cross-check of Section 8 in **direct.py** starts from 20 columns. Take the 13 constant rows first in the order of the list, then any seven of the remaining nine in list order. The 36 determinants are proportional by **one common nonzero scalar** to those on the kernel basis (before normalization). This also follows by adjoining seven kernel columns to a complementary basis and expanding the resulting block determinant.

To check all coefficients independently we scale link components by 22, and evaluate the full determinants by fraction-free elimination in $\mathbb Z[\sqrt5]$ on five distinct $z$ and seven distinct $w$ values. The bidegrees are at most $(4,6)$, since only four rows contain a $z$ and only six contain a $w$, each linearly. Thus 1,260 comparisons suffice by interpolation. Zero grid coordinates are allowed here since these are polynomial identities, not physical phases. Both implementations also retain zero determinants for the comparison.

**Attribution.** The ten-disk motif, the distinction between finite cells and stationary motions, and the open three-dimensional existence question come from [1]. Our modified planar geometry, lift to equal spheres, minimum-population question and bounds are submitted for review. The constructions in [1] that destroy hyperuniformity are not used.

1. M. A. Klatt, A. Acuaviva, E. Rozas García and S. Torquato, [Defects in overconstrained crystals make strictly jammed saturated packings of identical spheres nonhyperuniform](https://arxiv.org/abs/2612.32237v1) (19 December 2026), Definition 1, Proposition 2, Appendix A, Figure 8 and Table II.
2. R. Connelly, J. D. Shen and A. D. Smith, [Ball Packings with Periodic Constraints](https://doi.org/10.1007/s00454-014-9636-z), Discrete Comput. Geom. **52** (2014), 754 ff.; see also the [preprint](https://arxiv.org/abs/1301.0664), Sections 4–6.
