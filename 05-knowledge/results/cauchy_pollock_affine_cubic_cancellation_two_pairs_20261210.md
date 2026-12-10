# Five affine tetrahedral summands can lose their cubic only by pairing

December 10, 2026. The symmetric-pair constructions for [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) turn two active variables into a binary diagonal quadratic and leave one singleton. The question here was whether another rational affine substitution cancels the cubic and leaves a better quadratic model. **At maximal active rank, there is no other rational shape.** This says nothing against nonlinear substitutions or unrestricted representations.

Let $T(t)=t(t+1)(t+2)/6$ and take five rational affine forms $a_i+L_i$, with homogeneous linear parts $L_i$ on any rational parameter space. Suppose $\sum_{i=1}^5 T(a_i+L_i)$ has degree at most two. The rank of the map with rows $L_i$ is at most two. If the rank is two, after relabeling the rows are exactly

$$
 (L,-L,M,-M,0),\qquad L,M\text{ independent}.
$$

Equivalently the cubic $\sum X_i^3=0$ in $\mathbb P^4_\mathbb Q$ has exactly 15 rational lines: choose one zero coordinate and one of the three matchings of the other four. Over larger fields there are many more lines (cf. [Roulleau's Fano-surface paper](https://www.i2m.univ-amu.fr/perso/xavier.roulleau/Site_Pro_English/Publications_files/Roulleau%2C%20The%20Fano%20surface%20of%20the%20Fermat%20cubic%20threefold%2C%20the%20del%20Pezzo%20surface%20of%20degree%205%20and%20a%20ball%20quotient.pdf)); the proof here uses parity plus the exponent-three case of Fermat's last theorem.

## Rank and reduction modulo two

The vanishing cubic term is equivalent to $\sum L_i^3=0$. If some three-dimensional rational subspace lay in the cubic cone, choose three of its coordinate forms as independent coordinates $x,y,z$. A nonzero vector in the common kernel of the remaining two forms would, upon directional differentiation, give $v_1x^2+v_2y^2+v_3z^2=0$, an impossibility. Thus at most two active parameters remain.

For rank two, choose an integral basis of the saturated lattice of the image plane in $\mathbb Z^5$. Its columns are independent modulo two, because a saturated lattice extends to a basis of the ambient lattice. In these coordinates each row of the matrix modulo two is one of $0,x,y,x+y$. Let the nonzero row-type counts be $A,B,C$. The cubic coefficients reduce to $A+C,B+C,C,C$ in the two pure and two mixed monomials. Hence $A,B,C$ are all even. Independence and a total of five rows force two copies each of exactly two nonzero types. Changing the two coordinates modulo two and relabeling, the reductions are $(x,x,y,y,0)$.

## The unique lifting pattern

For a pair $(i,j)$ for which the reduction of $L_i+L_j$ is nonzero, pick a primitive integral generator of its kernel in the two-dimensional parameter lattice. Its reduction is the nonzero point of the reduced kernel: for primitive coefficients this follows by swapping the coefficients and negating one of them. The three complementary coordinates have cube sum zero at that point, so one of them is zero over $\mathbb Q$ by Fermat's last theorem for exponent three. Whenever two complementary coordinates are odd, the third must be the zero coordinate.

- For pairs $(1,3)$ and $(2,3)$, the reduced kernel is $x=y\ne 0$. The third complementary coordinate, $L_5$, must vanish at both rational kernels.
- For pair $(1,5)$ the reduced kernel is $x=0$ and the forced zero is $L_2$. For $(2,5)$ it is $L_1$. Likewise the pairs $(3,5)$ and $(4,5)$ force $L_4$ and $L_3$ respectively.

Suppose $s=L_5$ were nonzero. The first two pairs give $L_1=L_2=-L_3$ on $\ker s$. These common values cannot vanish there: then the cubic identity would also force $L_4$ to vanish, contradicting rank two. Thus $t=L_1,s$ are independent rational coordinates and $L_2=t+\lambda s$. Pair $(1,5)$ gives $\lambda=1$, because $L_2$ vanishes on $t+s=0$. But pair $(2,5)$ forces $t=0$ on $t+2s=0$, a contradiction over the rationals. Therefore $L_5=0$. The same pair tests now give $L_2$ proportional to $L_1$ and $L_4$ to $L_3$. The spanning rank and the original cubic identity force the respective ratios to be $-1$.

## Consequence for Pollock

Let $u=(a_1+a_2)/2$, $v=(a_3+a_4)/2$, $x=L+(a_1-a_2)/2$, $y=M+(a_3-a_4)/2$. The complete rank-two model is

$$
 T(a_5)+2T(u)+2T(v)+(u+1)x^2+(v+1)y^2.
$$

For integer nonnegative indices the parameters must satisfy the original integrality and positivity constraints. This includes unequal and half-integral centers. It does not show that a union over many centers cannot cover all targets. It says that the existing two-pair model already contains *every* full-rank rational affine cancellation of the cubic. A route to a genuinely different quadratic reduction must leave that model, for example by using nonlinear substitutions or stronger arithmetic information about admissible centers.

## Archive transfers

- [Burnside core-kernel quadratic form](https://github.com/eliottcassidy2000/math/commit/97a6840ed6c46620314e2b538faaafb5e6d60c10) suggested classifying the retained quadratic parameters rather than assuming a low-degree description retained all directions.
- [Bivariate tournament Eulerian formula](https://github.com/eliottcassidy2000/math/commit/331824a3b71c1860fa38b609089036e0a795176f) supplied a negative control: a degree drop caused by one specialization need not persist as an identity. Here we impose the entire homogeneous cubic.
- [Parity–Hasse carrier audit](https://github.com/eliottcassidy2000/math/commit/d22036497a63de7fbd67d68998ce9bee0b915508) suggested attaching a separate lift test to a small parity footprint. The footprint gives 15 possible reductions; the rational Fermat-curve test proves unique lifting.
- The seminar's tame base-change thresholds and rank-two marked-address bounds also distinguish coarse reduction from what can be recovered on the original field. That is an analogy, not an implication. The marked measure envelopes and conditional greedy law are average or restricted-family statements; the classification here is exact for every rational affine map satisfying the degree condition.
