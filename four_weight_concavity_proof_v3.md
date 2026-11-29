# Strict concavity of four-weight Bernoulli-sum entropy

## Status and scope

This is a computer-assisted proof draft for the following statement. The analytic part is verified by exact symbolic computation in `four_weight_series_audit_independent.py`. The finite classification is generated over `QQ` by SageMath 10.10 and is reproducible using `four_weight_geometry_certificate.py` (or the original classifier). The classification is exact, but as with any computer-assisted proof, the software version, source, and execution record should accompany a publication and the argument should receive independent mathematical review.

## Theorem

Let `B_1,...,B_4` be independent Bernoulli random variables with common parameter `p`, and let `w_1,...,w_4` be arbitrary positive real numbers. Put

\[
S=\sum_{i=1}^4w_iB_i,
\qquad
H(p)=-\sum_s q_s(p)\log q_s(p),
\]

where `q_s(p)=Pr(S=s)` and the sum is over distinct subset sums. Then, with natural logarithms,

\[
\boxed{H''(p)\le -16+6\log6\quad (0<p<1).}
\]

The bound is sharp: equality occurs when all four weights are equal and `p=1/2`. In particular, `H` is strictly concave on `(0,1)`, extends continuously and concavely to `[0,1]`, and has its unique maximum at `p=1/2`.

---

## 1. Complete finite reduction to subset-sum collision patterns

For a subset `A` of `{1,2,3,4}`, write `w(A)=sum_{i in A}w_i`. A collision between two distinct subset sums is

\[
w(A)=w(B).
\]

After cancelling `A intersect B`, the two remaining sets are disjoint and nonempty because all weights are positive. Thus every collision is represented by

\[
c\cdot w=0,
\qquad c\in\{-1,0,1\}^4,
\]

where `c` contains both a `+1` and a `-1`. Conversely, each such vector describes a possible equality between two disjoint nonempty subset sums. There are

\[
\frac{3^4-2\cdot2^4+1}{2}=25
\]

vectors up to the identification `c ~ -c`, hence 25 distinct candidate collision hyperplanes.

Normalize positive weights by `w_1+w_2+w_3+w_4=1`, and write

\[
w_1=x,\quad w_2=y,\quad w_3=z,\quad w_4=1-x-y-z.
\]

The positive-weight domain is the interior of the rational simplex

\[
\Delta=\{(x,y,z):x,y,z\geq0,\ x+y+z\leq1\}.
\]

The collision equation becomes

\[
(c_1-c_4)x+(c_2-c_4)y+(c_3-c_4)z+c_4=0.
\]

### 1.1 Why the arrangement enumeration is exhaustive

Let `A` be the arrangement of these 25 affine hyperplanes in `QQ^3`. Every normalized positive real weight vector belongs to the relative interior of exactly one arrangement face: its face is determined by the signs (negative, zero, positive) of the 25 collision forms.

The following exact filtering lemma justifies the classifier's clipping procedure.

**Clipping lemma.** Let `F` be a closed face of the arrangement and let `C=F intersect Delta`. Since `Delta` is bounded, every nonempty `C` is a bounded rational polytope. The relative interior of `F` meets the open simplex `Delta°` if and only if:

1. `C` is nonempty;
2. `dim(C)=dim(F)`; and
3. the average of all vertices of `C` has all four barycentric weight coordinates strictly positive.

**Proof.** If `relint(F)` meets `Delta°`, then a point of intersection has a relative neighborhood in the affine hull of `F` still inside both `F` and `Delta°`. Hence `C` has the same dimension as `F`; its relative interior contains points with all four weights positive. Conversely, if `dim(C)=dim(F)`, then `C` has nonempty relative interior in the affine hull of `F`. The average of all vertices of a bounded polytope lies in its relative interior. Because `C` has full dimension in `aff(F)`, a nonzero arrangement inequality defining the relative interior of `F` cannot vanish at a relative-interior point of `C`: if an affine function nonnegative on `C` vanished at such a point, it would vanish throughout `aff(F)`. Thus `relint(C)` lies in `relint(F)`. If the vertex-average has all four barycentric coordinates positive, it lies in `Delta°`, proving the intersection is nonempty. The converse positivity statement follows by the same relative-interior argument. `\square`

All calculations in this step are exact over `QQ`. Since the arrangement and simplex have rational defining equations, every nonempty relatively open cell meeting the real positive simplex contains rational points; no real sign pattern is lost by computing the arrangement over `QQ`.

### 1.2 Sage face enumeration and the recorded certificate

The run was performed using SageMath **10.10**. The documented `HyperplaneArrangements.closed_faces(labelled=True)` method returns all closed arrangement faces with their canonical sign vectors; Sage documents a one-to-one correspondence between these closed faces and the open sign-pattern cells. The Sage 10.10 source also gives the incremental loop invariant `faces == H_k.closed_faces()` after processing the first `k` hyperplanes, and constructs the zero, positive, and negative intersections exactly. See:

- SageMath 10.10 source, `arrangement.py`, method `closed_faces`: <https://sources.debian.org/src/sagemath/10.10-3/src/sage/geometry/hyperplane_arrangement/arrangement.py/>
- SageMath hyperplane-arrangement reference: <https://doc.sagemath.org/html/en/reference/discrete_geometry/sage/geometry/hyperplane_arrangement/arrangement.html>

The user's exact Sage run and compact independent JSON audit recorded the following. A separate standard-library Python implementation was subsequently written from scratch: it reconstructs all 25 collision planes directly from subset-mask pairs and subdivides the positive simplex using exact `Fraction` arithmetic, without reading the JSON or calling Sage. It independently reproduces the 1,519 retained cells, the same dimension counts, and the identical 23 raw classes and 23 profiles. Its reproducibility file is `four_weight_geometry_audit_pure_python.py`.

The user's exact run and compact independent JSON audit recorded:

| Quantity | Count |
|---|---:|
| Collision hyperplanes | 25 |
| All closed arrangement faces | 5,299 |
| Retained faces meeting the positive simplex | 1,519 |
| Retained dimensions 0, 1, 2, 3 | 75, 424, 684, 336 |
| Distinct retained sign vectors | 1,519 |
| Raw subset-mask partitions up to coordinate permutation | 23 |
| Entropy profiles | 23 |

The retained-face dimensions sum to 1,519. The compact JSON audit independently reconstructed every retained representative's 16 subset sums using Python `Fraction` arithmetic. It found zero invalid representatives, zero raw-partition mismatches, zero entropy-profile mismatches, and exact agreement between the profile and raw-class sets reconstructed from all retained faces and the stored 23 records. All 23 notebook representative profiles were recovered.

A separate equation audit generated the collision normals directly from all ordered pairs of the 16 subset masks. It found 25 normals, and the actual Sage hyperplane equation set matched the independently generated affine equations exactly. It also verified the affine substitution on 75 rational test pairs (25 equations at each of three positive rational weights).

**Count clarification.** The v2 classifier has a stale field name `expected_36_raw_23_profiles`; its Boolean expression actually checks 23 permutation-canonicalized raw partition classes and 23 profiles. The verified count for this classification is 23/23. No claim of 36 permutation-canonicalized raw classes is made here.

### 1.3 Representatives

The 23 sorted positive-integer representatives used to reconstruct the profiles are

\[
\begin{gathered}
(1,1,1,1), (1,1,1,2), (1,1,1,3), (1,1,2,2), (1,1,1,4),\\
(1,1,2,3), (1,1,2,4), (1,1,3,3), (1,2,2,3), (1,1,2,5),\\
(1,1,3,4), (1,2,3,3), (1,1,3,5), (1,2,3,4), (1,1,3,6),\\
(1,2,3,5), (1,2,3,6), (1,2,4,5), (1,3,3,5), (1,2,3,7),\\
(1,2,4,7), (1,2,4,8), (1,3,5,7).
\end{gathered}
\]

The finite arrangement computation is the step asserting that every positive real four-weight vector has the same subset-sum collision data, up to coordinate relabelling, as one of these 23 representatives. The analytic argument below proves the entropy claim for every profile in this exhaustive list.

---

## 2. Entropy polynomials and symmetry

For a distinct subset sum `s`, define

\[
N_{s,r}=\#\{A\subseteq\{1,2,3,4\}: |A|=r,\ w(A)=s\}.
\]

Then

\[
q_s(p)=\sum_{r=0}^4N_{s,r}p^r(1-p)^{4-r}.
\]

Put `u=1-2p` and

\[
P_s(u)=16q_s((1-u)/2)
=\sum_{r=0}^4N_{s,r}(1-u)^r(1+u)^{4-r}.
\]

Thus

\[
H((1-u)/2)=\log16-\frac1{16}\sum_sP_s(u)\log P_s(u).
\]

Complementing subsets sends a sum `s` to `W-s`, where `W=sum_i w_i`, and sends `p` to `1-p`. Therefore `H(p)=H(1-p)`, so the expansion about `u=0` is even:

\[
H((1-u)/2)=h_0+h_2u^2+h_4u^4+h_6u^6+\cdots.
\]

## 3. The two low-order coefficients

For each support class `s`, put

\[
n_s=\sum_{r=0}^4N_{s,r},\quad
b_s=\sum_{r=0}^4(r-2)N_{s,r},\quad
a_s=\sum_{r=0}^4((r-2)^2-1)N_{s,r}.
\]

At `p=1/2`,

\[
q_s=\frac{n_s}{16},\qquad q'_s=\frac{b_s}{4},\qquad q''_s=a_s.
\]

### 3.1 Second derivative

The entropy derivative formula gives

\[
-H''(1/2)=R+\sum_n A_n\log(n/16),
\]

where

\[
R=\sum_s\frac{b_s^2}{n_s},\qquad A_n=\sum_{s:n_s=n}a_s.
\]

Exact integer/rational reconstruction of the 23 profiles verifies, in every case,

\[
\sum_nA_n=0,\quad 0\leq A_1\leq6,\quad A_n\leq0\ (n\geq2),
\quad n\leq6,\quad R\geq13.
\]

Set `c_n=-A_n` for `n>=2`. Then `sum c_n=A_1<=6`, and

\[
-H''(1/2)=R-\sum_{n\geq2}c_n\log n
>13-6\log6>1,
\]

where `log 6<2`. Hence

\[
H''(1/2)<-1,\qquad h_2=H''(1/2)/8<-1/8.
\]

### 3.2 Fourth derivative

Exact differentiation gives

\[
H''''(1/2)=B+C_2\log2+C_3\log3.
\]

For the 23 profiles, exact arithmetic verifies `B<=-128`; the complete set of possible logarithmic coefficient pairs is

\[
\{(240,-144),(-192,144),(48,0),(-96,48),
(96,-48),(48,-48),(0,0),(-48,0)\}.
\]

The corresponding logarithmic corrections divided by 48 are, respectively,

\[
\log(32/27),\ \log(27/16),\ \log2,\ \log(3/4),
\log(4/3),\ \log(2/3),\ 0,\ -\log2.
\]

Each is strictly less than 1 (for the positive cases, use `e>2`). Therefore

\[
H''''(1/2)<-128+48=-80,
\qquad h_4=H''''(1/2)/384<-5/24.
\]


### 3.3 Sharp uniform midpoint curvature

The exact midpoint data can be compressed into

\[
-H''(1/2)=R-\sum_{n\in\{2,3,4,6\}}c_n\log n,
\]

where `R` is rational and the `c_n` are nonnegative integers. The exact data for the 23 profiles are:

| Profile | `R` | `c_2` | `c_3` | `c_4` | `c_6` |
|---:|---:|---:|---:|---:|---:|
| 1 | 16 | 0 | 0 | 0 | 6 |
| 2 | 29/2 | 0 | 0 | 6 | 0 |
| 3 | 14 | 0 | 6 | 0 | 0 |
| 4 | 44/3 | 0 | 2 | 4 | 0 |
| 5 | 16 | 0 | 6 | 0 | 0 |
| 6 | 41/3 | 2 | 4 | 0 | 0 |
| 7 | 13 | 6 | 0 | 0 | 0 |
| 8 | 16 | 0 | 0 | 4 | 0 |
| 9 | 44/3 | 2 | 4 | 0 | 0 |
| 10 | 15 | 6 | 0 | 0 | 0 |
| 11 | 44/3 | 0 | 4 | 0 | 0 |
| 12 | 44/3 | 4 | 2 | 0 | 0 |
| 13 | 14 | 4 | 0 | 0 | 0 |
| 14 | 14 | 6 | 0 | 0 | 0 |
| 15 | 16 | 4 | 0 | 0 | 0 |
| 16 | 14 | 4 | 0 | 0 | 0 |
| 17 | 13 | 2 | 0 | 0 | 0 |
| 18 | 15 | 4 | 0 | 0 | 0 |
| 19 | 16 | 6 | 0 | 0 | 0 |
| 20 | 15 | 2 | 0 | 0 | 0 |
| 21 | 14 | 0 | 0 | 0 | 0 |
| 22 | 16 | 0 | 0 | 0 | 0 |
| 23 | 16 | 2 | 0 | 0 | 0 |

The elementary strict estimates

\[
\log2<7/10,\quad \log3<11/10,\quad \log4<7/5,\quad \log6<9/5
\]

follow from the positive Taylor partial sums

\[
e^{7/10}>12013/6000>2,\quad
 e^{11/10}>36015101/12000000>3,\quad
 e^{9/5}>7542629/1250000>6.
\]

Using them in rows 2 through 23 gives rational lower certificates for `-H''(1/2)` whose minimum is `61/10`. Hence those 22 profiles satisfy

\[
-H''(1/2)>61/10>6.
\]

Profile 1 is the all-equal weight case. It has

\[
-H''(1/2)=16-6\log6.
\]

To compare it with the other profiles, we use `log 6 > 5/3`. Indeed, for the exponential series at `5/3`, after the term of degree four the successive-term ratios are at most `5/18`, so the tail is bounded by a geometric series:

\[
e^{5/3}<\sum_{j=0}^{4}\frac{(5/3)^j}{j!}
+\frac{(5/3)^5/5!}{1-5/18}
=\frac{133867}{25272}<6.
\]

Thus `16-6 log 6 < 6`, making profile 1 the unique profile with the largest midpoint curvature. We have proved

\[
-H''(1/2)\ge16-6\log6,
\]

with equality precisely for the all-equal profile. This sharpening is independently checked by `four_weight_uniform_curvature_audit.py` using exact rational arithmetic.

---

## 4. All higher even Taylor coefficients

Exact polynomial factorization of the 23 profiles shows that every factor of every `P_s` is among

\[
1-\alpha u,\qquad
\alpha\in\mathcal A:=\{1,-1,1/2,-1/2,1/3,-1/3,i,-i\},
\]

with positive constant factor `gamma_s`. Thus

\[
P_s(u)=\gamma_s\prod_{\alpha\in\mathcal A}(1-\alpha u)^{m_{s,\alpha}}.
\]

Define the aggregate factor polynomials

\[
R_\alpha(u)=\sum_s m_{s,\alpha}P_s(u).
\]

Across the 23 profiles, the aggregates take only nine distinct forms. The profile memberships and complete nonzero aggregate polynomials are:

| Family | Profiles | Nonzero aggregate polynomials |
|---|---|---|
| 1 | 1, 5, 8, 15, 19, 22, 23 | `R_-1=32+32u`; `R_1=32-32u` |
| 2 | 2 | `R_-1=-2u^4+2u^3+6u^2+30u+28`; `R_-1/2=2u^4+2u^3-6u^2-2u+4`; `R_1=-2u^4-2u^3+6u^2-30u+28`; `R_1/2=2u^4-2u^3-6u^2+2u+4` |
| 3 | 3, 13, 21 | `R_-1=2u^4+4u^3+28u+30`; `R_-i=2-2u^4`; `R_1=2u^4-4u^3-28u+30`; `R_i=2-2u^4` |
| 4 | 4, 12 | `R_-1=u^4+4u^3+2u^2+28u+29`; `R_-1/3=-u^4-4u^3-2u^2+4u+3`; `R_1=u^4-4u^3+2u^2-28u+29`; `R_1/3=-u^4+4u^3-2u^2-4u+3` |
| 5 | 6 | `R_-1=-u^4+4u^3+6u^2+28u+27`; `R_-1/3=u^4+2u^3-4u^2-2u+3`; `R_1=-u^4-4u^3+6u^2-28u+27`; `R_1/3=u^4-2u^3-4u^2+2u+3` |
| 6 | 7, 17 | `R_-1=2u^4+6u^3+2u^2+26u+28`; `R_-i=2-2u^4`; `R_1=2u^4-6u^3+2u^2-26u+28`; `R_i=2-2u^4` |
| 7 | 9, 11 | `R_-1=-u^4+2u^3+4u^2+30u+29`; `R_-1/3=u^4+2u^3-4u^2-2u+3`; `R_1=-u^4-2u^3+4u^2-30u+29`; `R_1/3=u^4-2u^3-4u^2+2u+3` |
| 8 | 10, 18, 20 | `R_-1=2u^3+2u^2+30u+30`; `R_1=-2u^3+2u^2-30u+30` |
| 9 | 14, 16 | `R_-1=4u^3+4u^2+28u+28`; `R_1=-4u^3+4u^2-28u+28` |

The term `sum_s P_s(u) log(gamma_s)` is a polynomial of degree at most four. Hence it does not affect coefficients of `u^(2k)` for `k>=3`. Using

\[
\log(1-\alpha u)=-\sum_{n\geq1}\frac{\alpha^n u^n}{n},
\]

the coefficient `T_k` of `u^(2k)` in `sum_s P_s log P_s` is

\[
T_k=-\sum_{\alpha\in\mathcal A}\sum_{r=0}^4
\frac{r_{\alpha,r}\alpha^{2k-r}}{2k-r},
\qquad R_\alpha(u)=\sum_{r=0}^4r_{\alpha,r}u^r.
\]

Exact extraction gives the following nine family formulas. Let

\[
D_k=k(k-2)(k-1)(2k-3)(2k-1).
\]

For `k>=3`:

\[
\begin{aligned}
T_1(k)&=\frac{32}{k(2k-1)},\\
T_2(k)&=\frac{2(4k-7)(8k^2-19k+12)}{D_k}
-\frac{12(6k^3-7k^2-3k+2)}{4^kD_k},\\
T_3(k)&=\frac{4(4k-9)(4k-5)}{k(k-2)(2k-3)(2k-1)}
+\frac{4(-1)^k}{k(k-2)},\\
T_4(k)&=\frac{2(32k^3-140k^2+194k-87)}{D_k}
+\frac{6(16k^3-12k^2+2k-3)}{9^kD_k},\\
T_5(k)&=\frac{2(32k^3-132k^2+178k-81)}{D_k}
-\frac{6(32k^3-48k^2+7k+3)}{9^kD_k},\\
T_6(k)&=\frac{2(32k^3-140k^2+191k-84)}{D_k}
+\frac{4(-1)^k}{k(k-2)},\\
T_7(k)&=\frac{2(32k^3-136k^2+189k-87)}{D_k}
-\frac{6(32k^3-48k^2+7k+3)}{9^kD_k},\\
T_8(k)&=\frac{2(4k-5)(8k-9)}{k(k-1)(2k-3)(2k-1)},\\
T_9(k)&=\frac{4(16k^2-36k+21)}{k(k-1)(2k-3)(2k-1)}.
\end{aligned}
\]

### 4.1 Positivity for every integer `k>=3`

Put `j=k-3>=0`. Every common denominator displayed above is positive. The exact polynomial certificates used below are:

| Polynomial | Expansion after `k=j+3` |
|---|---|
| `B_2=6k^3-7k^2-3k+2` | `6j^3+47j^2+117j+92` |
| `A_2-B_2`, `A_2=(4k-7)(8k^2-19k+12)` | `26j^3+109j^2+136j+43` |
| `P_4=32k^3-140k^2+194k-87` | `32j^3+148j^2+218j+99` |
| `Q_4=16k^3-12k^2+2k-3` | `16j^3+132j^2+362j+327` |
| `P_5=32k^3-132k^2+178k-81` | `32j^3+156j^2+250j+129` |
| `Q_5=32k^3-48k^2+7k+3` | `32j^3+240j^2+583j+456` |
| `4P_5-Q_5` | `96j^3+384j^2+417j+60` |
| `P_6=32k^3-140k^2+191k-84` | `32j^3+148j^2+215j+93` |
| `P_6-2(k-1)(2k-3)(2k-1)` | `24j^3+100j^2+121j+33` |
| `P_7=32k^3-136k^2+189k-87` | `32j^3+152j^2+237j+120` |
| `4P_7-Q_5` | `96j^3+368j^2+365j+24` |
| `16k^2-36k+21` | `16j^2+60j+57` |

Every coefficient in the right-hand column is positive.

- **Family 1:** `T_1(k)` is manifestly positive.
- **Family 2:** With `A_2` and `B_2` as above, `A_2>B_2>0`; the negative-correction/main-term ratio is `6 B_2/(4^k A_2) < 6/4^k <= 3/32 < 1`.
- **Family 3:** The positive rational term dominates the absolute value of the alternating term because
  \[
  (4k-9)(4k-5)-(2k-3)(2k-1)=6(2j^2+4j+1)>0.
  \]
- **Family 4:** Both displayed terms are positive by the `P_4,Q_4` certificates.
- **Family 5:** `P_5,Q_5>0` and `Q_5<4P_5`; hence the negative-correction/main-term ratio is `3Q_5/(9^kP_5)<12/9^k<=4/243<1`.
- **Family 6:** The positive rational term dominates the absolute value of the alternating term because `P_6-2(k-1)(2k-3)(2k-1)>0`.
- **Family 7:** `P_7,Q_5>0` and `Q_5<4P_7`; the same `12/9^k<1` correction bound applies.
- **Family 8:** Both numerator factors `4k-5` and `8k-9` are positive.
- **Family 9:** Its numerator is positive by the final quadratic certificate.

Therefore

\[
T_r(k)>0\quad(r=1,\ldots,9,\ k\geq3).
\]

Since

\[
h_{2k}=-\frac{T_r(k)}{16},
\]

we have `h_(2k)<0` for every `k>=3`.

## 5. Conclusion

The midpoint bounds establish `h_2<0` and `h_4<0`; the all-orders argument establishes `h_(2k)<0` for every `k>=3`. Thus every nonconstant coefficient in the even entropy expansion is strictly negative.

All logarithmic factors have `|alpha|<=1`, so the series converges for `|u|<1`, corresponding to `0<p<1`. It may be differentiated term by term on compact subintervals. Therefore

\[
H''(p)=4\sum_{k\geq1}(2k)(2k-1)h_{2k}(1-2p)^{2k-2}
\leq H''(1/2)\leq -16+6\log6<0.
\]

This proves the sharp uniform curvature bound, and hence strict concavity, for every profile in the exact 23-profile classification. Together with the exhaustive arrangement reduction, it proves the stated four-weight theorem, conditional on the correctness of the exact face-enumeration argument and its reproducible implementations.

At the endpoints, the entropy is continuous with `H(0)=H(1)=0` (use `x log x -> 0` as `x->0+`), so the function extends concavely to `[0,1]`. Strict concavity gives the unique maximizer `p=1/2`.

---

## 6. Reproducibility bundle and audit status

Files:

- `four_weight_sage_classifier_v2.py`: original full exact arrangement classifier.
- `four_weight_geometry_certificate.py`: clean independent exact reconstruction of the 25 hyperplanes, exact affine-substitution checks, all closed faces, positive-simplex clipping, and the 23 profile set. Run in Sage 10.10.
- `four_weight_geometry_audit_pure_python.py`: a second exact geometry implementation using only the Python standard library and `Fraction`; no Sage or JSON input required.
- `four_weight_series_audit_independent.py`: exact SymPy reconstruction of all 23 profiles, factor checks, nine all-orders formulas, polynomial positivity certificates, and midpoint bounds.
- `four_weight_uniform_curvature_audit.py`: exact midpoint data table and sharp constant `16-6 log(6)`, using only the Python standard library.
- `four_weight_classification_v2.json`: original 727,230-byte full run record, retained by the user; it need not be pasted into chat.

The exact analytic audit has been executed successfully in both the user's Sage-enabled Python environment and the assistant's Python environment. The user's geometry equation audit reports Sage 10.10, 25 generated collision normals, exact equality of all 25 Sage hyperplanes with the independently generated equations, and 75/75 affine-substitution checks. The compact audit of the stored JSON reports 1,519 retained faces, all valid, with no mismatches.

For a fresh full geometry run:

```bash
mamba activate sage
python /mnt/c/Users/csmit/OneDrive/Desktop/bernoulli-entropy/four_weight_geometry_certificate.py
```

For the exact analytic audit:

```bash
mamba activate sage
python /mnt/c/Users/csmit/OneDrive/Desktop/bernoulli-entropy/four_weight_series_audit_independent.py
```

## 7. Literature context and limits of the claim

The associated recursive-overlap preprint, arXiv:2609.05546v2 (22 September 2026), proves two extremal cases and reports computational evidence for broader overlap sequences. The related MathOverflow discussion describes the four-weight problem as having 23 collision patterns, all checked numerically there, with seven analytic cases at the time of its update. This project appears to supply a systematic exact-classification plus all-orders analytic treatment of the four-weight case. That is a promising novelty claim, not a guarantee of priority or publication: a broader literature review and independent mathematical review remain necessary.

References:

1. J. Neunhäuserer, *Recursive overlap Bernoulli distributions and an entropy concavity conjecture*, arXiv:2609.05546v2 (2026): <https://arxiv.org/abs/2609.05546>.
2. J. Neunhäuserer, MathOverflow question and answer, *A recursive overlap construction of finite Bernoulli-sum laws and an entropy-concavity conjecture*: <https://mathoverflow.net/questions/514729/a-recursive-overlap-construction-of-finite-bernoulli-sum-laws-and-an-entropy-con>.
3. SageMath 10.10 source for hyperplane-arrangement face enumeration: <https://sources.debian.org/src/sagemath/10.10-3/src/sage/geometry/hyperplane_arrangement/arrangement.py/>.
4. E. Hillion and O. Johnson, *A proof of the Shepp–Olkin entropy concavity conjecture*, Bernoulli 23(4B) (2017), 3638–3649, DOI 10.3150/16-BEJ860.

## Final status

The data and symbolic calculations support a complete **computer-assisted proof** of strict concavity for four arbitrary positive weights. The most important remaining pre-publication steps are: execute the clean geometry certificate in Sage 10.10, archive the full terminal output and file hashes, ask an independent mathematician to review the classification lemma and all-orders inequalities, and complete the literature/priority check. No claim is made here for five or more weights.
