# Contacts among 2d+1 and 2d+2 separated points in R^d

For a finite set P in R^d with all distances at least 1, call a pair a *contact* if its distance is exactly 1 and a *noncontact* otherwise. Let f_d(n) be the largest number of contacts among n such points (Erdős Problem 1084).

**Theorem 1.** For every d >= 3, f_d(2d+1) = d(2d-1). Equivalently, 2d+1 points always have at least 2d noncontacts. For d >= 4 the extremal set is unique up to isometry: a regular cross-polytope with edge 1 together with the point at distance 1 from all vertices of one facet, on the side of its hyperplane that does not contain the cross-polytope.

**Theorem 2.** For every d >= 4, f_d(2d+2) = 2d^2, except when d = 4m(m+1) for an integer m >= 1 (d = 8, 24, 48, 80, ...), where f_d(2d+2) = 2d^2 + 1.

Since C(2d+2,2) = 2d^2+3d+1, Theorem 2 says that the least number of noncontacts is 3d+1, or 3d in the exceptional dimensions.

## 0. Constructions

Let e_1,...,e_d be the standard basis. The cross-polytope X = {±e_l/√2} has 2d points, d noncontacts (the opposite pairs, at distance √2) and all other distances 1. For a sign vector s put

    z(s) = a·s,   a = (1+√(d+1))/(√2·d),   the positive root of d·a^2 - √2·a - 1/2 = 0.

Then |z(s) - ε e_l/√2|^2 = d·a^2 + 1/2 - √2·a·ε·s_l equals 1 if ε = s_l and is larger than 1 otherwise. So z(s) has exactly d noncontacts with X, and X ∪ {z(s)} has 2d noncontacts. If s, s' differ in t places, |z(s)-z(s')|^2 = 4a^2·t, and 1/(4a^2) = (√(d+1)-1)^2/2.

* With s' = -s, t = d and 4a^2·d = 2(1+√(d+1))^2/d > 1. So X ∪ {z(s), z(-s)} is admissible with 3d+1 noncontacts.
* z(s), z(s') are in contact exactly when t = (√(d+1)-1)^2/2. This is an integer only if √(d+1) is rational, hence an integer r, and (r-1)^2 is even, so r = 2m+1, d = 4m(m+1), t = 2m^2 <= d. In these dimensions we get 3d noncontacts.

**(0.1)** Two points z(s), z(s') can be in contact only if d = 4m(m+1), with sign vectors that differ in exactly 2m^2 places.

It remains to prove the lower bounds on noncontacts.

## 1. The matrix N and three types of components

P is a finite set with all distances >= 1, n = |P|. Let N be the symmetric matrix indexed by P with N_pp = 0 and N_pq = |p-q|^2 - 1 >= 0. Let H be the graph of noncontacts: p ~ q iff N_pq > 0. e(·) counts edges of H. If Σx_p = 0, then Σ_{p≠q} x_p x_q |p-q|^2 = -2|Σx_p p|^2 gives

    x^T (I - N) x = 2 |Σ x_p p|^2 >= 0.                                            (1.1)

So I - N is positive semidefinite on 1^⊥, and its null space there is {x : Σx_p = 0, Σx_p p = 0}, of dimension ν(P) = n - 1 - dim aff P >= n - d - 1. All this applies to every subset of P.

For a connected component C of H let τ(C) be the largest eigenvalue of N[C]. By Perron–Frobenius it is simple with a positive eigenvector. C is *sub* if τ < 1 (single points are sub), *critical* if τ = 1, *super* if τ > 1. Critical and super components have at least 2 points.

**Lemma 1.**
(a) If there is a super component, all other components are sub.
(b) If there is no super component and a is the number of critical ones, then ν(P) = max(a-1, 0). Hence, if a >= 1 or if n >= d+2, then a >= n - d.
(c) If S is the super component and μ(S) = dim{y ∈ R^S : N[S]y = y}, then ν(P) <= μ(S) + 1.

*Proof.* (a) Let y, y' > 0 be the top eigenvectors of a super component and of another component with τ' >= 1. Choose s > 0 with y - s·y' ⊥ 1. Its value under (1.1) is (1-τ)|y|^2 + s^2(1-τ')|y'|^2 < 0, a contradiction.
(b) Now I - N is positive semidefinite on all of R^P, and its kernel is spanned by the a positive eigenvectors of the critical components. A vector in 1^⊥ on which the form vanishes is in this kernel. The kernel meets 1^⊥ in dimension a-1 if a >= 1, and 0 if a = 0. If a >= 1 then a = ν+1 >= n-d. If n >= d+2 then ν >= 1, so a >= 1.
(c) If x ⊥ 1 is a null vector of a form that is semidefinite on 1^⊥, then (I-N)x is orthogonal to 1^⊥, so (I-N)x = t·1. The null vectors with t = 0 form a subspace of codimension at most 1; they vanish on sub components and restrict to solutions of N[S]y = y. ∎

## 2. The centre of a critical set

**Lemma 2.** Let C ⊂ P be such that H[C] is connected with largest eigenvalue 1, let y > 0 be the eigenvector with Σy_p = 1, and c = Σ y_p p. Then |p-c|^2 = 1/2 for p ∈ C, and every z ∈ P\C has |z-c|^2 >= 1/2, with equality iff z is in contact with all of C.

*Proof.* For p ∈ C, Σ_q y_q|p-q|^2 = Σ_{q≠p} y_q(1+N_pq) = (1-y_p) + (Ny)_p = 1. For any point z, Σ_q y_q|z-q|^2 = |z-c|^2 + V with V = Σy_q|q-c|^2. So |p-c|^2 = 1-V on C; averaging with weights y, V = 1-V = 1/2. For z ∈ P\C all |z-q|^2 >= 1, so |z-c|^2 + 1/2 >= 1, with equality iff all these distances are 1. ∎

**Proposition 3.** Let C, c be as in Lemma 2, Z = {z ∈ P : |z-c|^2 = 1/2} ⊇ C, i = |P\Z|. Then H[Z] has no super component; let a be the number of its critical components. Then a >= 1, a >= n-i-d, and

    e(P) >= Σ_{K critical in Z} (|K|-1) + i·a + r >= (i+1)a + r,

where r counts the noncontacts inside P\Z and those inside Z outside critical components. Every point of P\Z has at least one noncontact with each critical component of Z.

*Proof.* For p ≠ q in Z, <p-c, q-c> = (1 - |p-q|^2)/2 = -N_pq/2. So the Gram matrix of Z-c is (I - N[Z])/2, which is positive semidefinite, and no component of Z is super. By Lemma 2 points of Z\C are in contact with all of C, so C is a critical component of Z and a >= 1; Lemma 1(b) for Z gives a >= |Z| - d. Let K be another critical component of Z, with centre c' and weights y'. Each p ∈ C is in contact with all of K, so |p-c'|^2 = 1/2, and |c-c'|^2 + 1/2 = Σ_{p∈C} y_p|p-c'|^2 = 1/2, so c' = c. Hence, by Lemma 2 applied to K, a point of P\Z has a noncontact with K. K is connected, so it has at least |K|-1 noncontacts inside. Add up. ∎

## 3. The part outside the super component

Let n >= 2d+1. If P had no super component, Lemma 1(b) would give a >= n-d critical components, each with at least 2 points, so 2(n-d) <= n, which is false. So P has a super component S. Let W = P\S and w = |W|. By Lemma 1(a) the components in W are sub. Every point of S is in contact with every point of W.

**Lemma 4.** Let w >= 1.
(a) w <= d+1, and S lies on a sphere centred at a point o of a flat of dimension D = d-w+1, in that flat, with radius ρ satisfying ρ^2 <= (w+1)/(2w). Seen from o, points of S have pairwise angles with cosine at most 1/(w+1), and exactly κ = 1 - 1/(2ρ^2) for contacts.
(b) If C ⊂ S is as in Lemma 2, then in Proposition 3 W ⊂ Z, W is a union of sub components of Z, and i >= n - 2d + w.

*Proof.* (a) Lemma 1(b) for W gives ν(W) = 0, so W is affinely independent. Let o, R be its circumcentre and circumradius in aff W. The points equidistant from all points of W form the flat through o orthogonal to aff W, of dimension d-(w-1), and points there at distance 1 from W have distance ρ from o with ρ^2 = 1-R^2. Here ρ > 0, since S has at least 2 points. With g the centroid of W, R^2 >= (1/w)Σ|p-g|^2 = (1/w^2)Σ_{pairs}|p-q|^2 >= (w-1)/(2w). So ρ^2 <= (w+1)/(2w). For s, s' ∈ S the cosine is 1 - |s-s'|^2/(2ρ^2) <= 1 - 1/(2ρ^2) <= 1/(w+1), with the first inequality an equality exactly for contacts.
(b) Points of W are in contact with all of C, so W ⊂ Z by Lemma 2. Components of H[W] are components of H, so also of H[Z], and they are sub. The a >= n-i-d critical components of Z have at least 2 points each and avoid W, so 2(n-i-d) + w <= n-i. ∎

## 4. Removing points one at a time

Write β(G) = e - v + (number of components) for the cyclomatic number of a graph G.

**Lemma 5.** Let P' be a set as in Section 1 with a super component S'. At least one of the following holds:
(α) there is v ∈ S' such that P'\{v} has no super component;
(β) there is v ∈ S' with β(H[S'\{v}]) <= β(H[S']) - 2;
(γ) μ(S') <= 1;
(δ) μ(S') <= 2 and H[S'] contains a cycle.

*Proof.* Assume (α) fails. Then for each cut vertex v of H[S'], P'\{v} has exactly one super component; it is a component D(v) of S'\{v}, because the other components of P' are sub, and the other components of S'\{v} are sub by Lemma 1(a).

*A central block.* There is a block B of H[S'] with B\{v} ⊂ D(v) for every cut vertex v ∈ B. If there is no cut vertex take B = S'. Otherwise choose a cut vertex v with |D(v)| minimal and let B be the block containing v with B\{v} ⊂ D(v). If a cut vertex u ∈ B, u ≠ v, had B\{u} not contained in D(u), then D(u) would miss B\{u}, in particular v. Then D(u) ∪ {u} is connected, avoids v and contains u ∈ D(v), so D(u) is a proper subset of D(v), contradicting minimality.

We use two standard facts: every vertex outside B is separated from the rest of B by a cut vertex v ∈ B, and for a vertex v each component of S'\{v} meets exactly one block containing v. So every vertex of S'\B lies in a sub component J of S'\{v} for some cut vertex v ∈ B. Let N[S']y = y. On such a J, (I - N[J])y_J = y_v·N[J,v], and I - N[J] is invertible, so y_J is a fixed multiple of y_v. Hence y is determined by its restriction to B, and there are numbers κ_v with

    (1-κ_v) y_v = Σ_{u ∈ B, u ~ v} N_uv y_u     for v ∈ B.                          (4.1)

S' is super, so it has at least 2 vertices, and B is a single edge, a cycle, or a 2-connected graph that is not a cycle.
*Edge {v,u}:* (4.1) at v gives y_u from y_v. So μ(S') <= 1, which is (γ).
*Cycle:* the values at two consecutive vertices determine all others by (4.1). So μ(S') <= 2, which is (δ).
*Otherwise* B has a vertex v with deg_B(v) >= 3. The graph S'\{v} has one component containing B\{v} and at most deg(v) - deg_B(v) others. So β(S'\{v}) = β(S') - deg(v) + #components(S'\{v}) <= β(S') - deg_B(v) + 1 <= β(S') - 2, which is (β). ∎

**The process.** Let n = 2d+j with j >= 1, and S, W as in Section 3. Starting from P, while there is a super component S' (always S' ⊂ S, since W stays sub), remove a point as in (α) if possible, otherwise as in (β). Let I ⊂ S be the set of removed points. β(H[S\I]) never increases and drops by at least 2 at each (β) step. The process ends in one of two ways.

* **Success:** P\I has no super component. The last removal is the only possible (α) step, so |I| <= ⌊β(S)/2⌋ + 1.
* **Stuck:** after s steps of type (β) only (γ) or (δ) holds. Lemma 1(c) and ν >= n-s-d-1 = d+j-1-s give, in case (γ), d+j-1-s <= 2, so β(S) >= 2s >= 2(d+j-3); and in case (δ), d+j-1-s <= 3 and a cycle is left, so β(S) >= 2s+1 >= 2(d+j-4)+1.

**Lemma 6.** In case of success with |I| <= n-d-2 there is C ⊂ S as in Lemma 2, and in Proposition 3 we have

    n - 2d + w <= i <= |I|.

*Proof.* P\I has at least d+2 points and no super component, so by Lemma 1(b) it has a critical component C. C ⊂ S since W is sub. The points of P\I outside C are in contact with all of C, so P\I ⊂ Z. The lower bound for i is Lemma 4(b) (for w = 0 it follows from 2(n-i-d) <= n-i). ∎

Finally, S is connected, so

    β(S) = e(S) - (n-w) + 1 = e(P) - e(W) - n + w + 1.                              (4.2)

## 5. Proof of Theorem 1

n = 2d+1, d >= 3. Assume e(P) <= 2d. By (4.2), β(S) <= w + e(P) - 2d - e(W) <= w.

*Possible w.* If w >= 1, S has 2d+1-w = 2D+w-1 points in dimension D = d-w+1 (Lemma 4). D = 0 is impossible, since S has at least 2 points. D = 1 means w = d and d+1 >= 4 points on a 0-sphere: impossible. D = 2 means w = d-1 and w+3 points on a circle with angles at least arccos(1/(w+1)). For w >= 3 this needs 6·75.5° > 360°: impossible. So w <= d-2, or (d,w) = (3,2).

*Case w <= d-2.* The process is not stuck: (γ) needs 2(d-2) <= β(S) <= w <= d-2, impossible. (δ) needs 2d-5 <= β(S) <= w <= d-2, so d = 3, w = 1, β(S) = 1 and e(P) = 2d. So if d >= 4, or if e(P) < 2d, we have success with |I| <= ⌊w/2⌋+1 <= d-1 = n-d-2. By Lemma 6, w+1 <= i <= ⌊w/2⌋+1, so w = 0 and i = 1. Then a >= d and e(P) >= (i+1)a >= 2d.

*Case (d,w) = (3,2), assuming e(P) <= 5.* S has 5 points on a circle, contacts are at an angle θ with cos θ = κ <= 1/3, so θ > 60° and all angles are at least θ. Only cyclically adjacent points can be in contact, so S has at most 5 contacts, and 5 only if θ = 72°. Hence e(S) >= 5, so e(S) = 5, e(W) = 0 and θ = 72°. But e(W) = 0 means that the two points of W are at distance 1, so ρ^2 = 3/4 and cos θ = 1/3 ≠ cos 72°. Contradiction.

So e(P) >= 2d for all d >= 3.

*Uniqueness for d >= 4.* If e(P) = 2d, the case w <= d-2 applies and w = 0, i = 1. Z has 2d points and a >= d critical components, so these are exactly d pairs. A critical pair has N = 1, that is distance √2, and all other pairs in Z are contacts. By the Gram matrix in Proposition 3, Z is the cross-polytope X with centre c. The remaining point z has exactly d noncontacts, one with each pair. With c = 0 this says |z|^2 + 1/2 - √2|z_l| = 1 for all l, so |z_l| = g for a common g with d·g^2 - √2·g - 1/2 = 0, g > 0. So z = z(s) for a sign vector s. ∎

## 6. Proof of Theorem 2

n = 2d+2, d >= 4. Assume e(P) <= 3d. By (4.2), β(S) <= d + w - 1 - e(W). We show that d = 4m(m+1) and e(P) = 3d.

*Possible w.* If w >= 1, S has 2D+w points in dimension D = d-w+1. D = 0 and D = 1 are impossible as before. D = 2 means w = d-1 >= 3 and w+4 >= 7 points on a circle with angles above 75°: impossible. D = 3 means w = d-2 and w+6 points on a 2-sphere with cosines at most 1/(w+1). For w >= 3 these include 9 points with all angles at least arccos(1/4) > 75.5°. By the theorem of L. Fejes Tóth (1943), among N points of the 2-sphere two have angular distance at most arccos((cot^2 ω - 1)/2), ω = Nπ/(6(N-2)); for N = 9 this is less than 73.5°. Impossible. So w <= d-3, or (d,w) = (4,2).

*Case w <= d-3.* β(S) <= 2d-4. Stuck in (γ) needs β(S) >= 2(d-1), and in (δ) β(S) >= 2d-3. So we have success with |I| <= ⌊(d+w-1)/2⌋ + 1 <= d-1 <= n-d-2. By Lemma 6, w+2 <= i <= |I| <= d-1. By Proposition 3, a >= d+2-i and

    e(P) >= (i+1)a >= (i+1)(d+2-i) >= 3d,

because the last product is concave in i and equals 3d at i = 2 and at i = d-1. As e(P) <= 3d, equality holds everywhere: i ∈ {2, d-1}, a = d+2-i, all critical components of Z are pairs at distance √2, each point of P\Z has exactly one noncontact with each of these pairs, and there are no other noncontacts.

- *i = 2.* Z has 2d points and a = d, so Z = X, and as in Section 5 the other two points are z(s), z(s'). They are in contact, so d = 4m(m+1) by (0.1).
- *i = d-1 (>= 3).* Then ⌊(d+w-1)/2⌋ >= d-2, so w = d-3. Also a = 3 and |Z| = d+3 = 6+w, so Z consists of three pairs and W. With c = 0, the Gram matrix shows Z = {±e_1/√2, ±e_2/√2, ±e_3/√2, e_4/√2, ..., e_d/√2} for an orthonormal basis. The d-1 points of P\Z and the d-3 points of W are pairwise in contact, and at most d+1 points of R^d are pairwise at distance 1, so 2d-4 <= d+1 and d <= 5. For z ∈ P\Z put g = (|z|^2 - 1/2)/√2 > 0. One noncontact with each pair means |z_l| = g for l <= 3, contact with W means z_l = g for l >= 4. So |z|^2 = d·g^2 and z = z(s) for a sign vector s. Two such points are in contact, so by (0.1) d >= 8. Contradiction.

*Case (d,w) = (4,2), e(P) <= 12.* S has 8 points on a 2-sphere, with e(S) <= 12 - e(W), so S has at least 16 + e(W) contacts. If κ <= 0 there would be at most 6 points, so 0 < κ <= 1/3 and contacts are at an angle θ < 90°, the smallest angle that occurs. Two contacts of the same point that are at angle >= θ from each other make at that point a spherical angle at least A, cos A = (κ-κ^2)/(1-κ^2) = κ/(1+κ) <= 1/4, so A > 75.5° and every point has at most 4 contacts. So there are exactly 16 contacts, the contact graph Γ is 4-regular, and e(W) = 0. Then the two points of W are at distance 1, ρ^2 = 3/4, κ = 1/3 and A = arccos(1/4) = 75.52...°.

Draw contacts as great-circle arcs of length θ. Two arcs pq, rs on different great circles do not cross: if they crossed at x, then pr + qs < (px + xr) + (qx + xs) = 2θ, so one of pr, qs would be less than θ. No vertex r is inside an arc pq, since then pr < θ; so two arcs on one great circle do not overlap either. So Γ is a plane graph. It is connected, since a 4-regular component has at least 5 vertices. By Euler it has 10 faces, whose boundary lengths are at least 3 and add up to 32. So the lengths are 3 (eight times), 4, 4, or 3 (nine times), 5. The four face angles at a vertex are at least A and add up to 360°, so each is at most 360° - 3A = 133.4...° < 180°. Hence a face of length 3 is the inner side of an equilateral triangle, with angles A. Since 4A ≠ 360°, so every vertex has a corner in a face of length at least 4. In the second case there are only 5 such corners for 8 vertices: impossible. In the first case there are 8, so each vertex has exactly one, equal to 360° - 3A = 133.4...°. So a face of length 4 has four different vertices a, b, c, d in this order, taken as unit vectors, with consecutive inner products 1/3 and four angles α = 360° - 3A. Here cos α = cos 3A = 4/64 - 3/4 = -11/16. The law of cosines at b gives a·c = 1/9 + (8/9)cos α = -1/2, and at a it gives b·d = -1/2. But b and d are different unit vectors with inner product 1/3 with both a and c, so they are (2/3)(a+c) ± y·u with u a unit normal to a and c and y^2 = 1 - 4/9 = 5/9. So b·d = 4/9 - 5/9 = -1/9. Contradiction.

So e(P) >= 3d+1 unless d = 4m(m+1), and e(P) >= 3d always. With Section 0 this proves Theorem 2. ∎

## Remarks

1. For n = 2d+j with fixed j, X together with j points z(s) whose sign vectors are pairwise far enough apart has at most (j+1)d + C(j,2) noncontacts. Proposition 3 gives e(P) >= (i+1)(d+j-i) >= (j+1)d whenever it applies with j <= i <= d-1 (so j <= d-1). We do not prove that this is the minimum for j >= 3.
2. Theorem 2 is stated for d >= 4. For d = 3 the same formula gives f_3(8) = 18, which agrees with the value reported in the literature on small sphere clusters; it is not proved here.
   For d = 4 the extremal sets with 10 points are not unique: numerical search finds several with different distances.
3. These are exact values for n close to 2d. They say nothing new about the growth of f_d(n) for fixed d and n → ∞, which is the main question of Problem 1084.
