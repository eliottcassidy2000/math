# Cyclic 58/223 — 000023: even tournament switch rank spectrum and the extra radical bit
Source: [pinned shallow-circuit opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000023-pke-from-shallow-ciphers/README.md), high-level local-to-global structure only. Independent tournament matrix analysis continuing [the odd-order switch law](https://github.com/eliottcassidy2000/math/commit/4c3d5cf8764f56cc5f377d1d9e8950253a08ca46). No cipher analysis or protocol construction.

For even n=2s+2 let W be the even-weight hyperplane (dim N=n−1), q(x)=C(wt(x),2), P its polar form on full space (nondegenerate). P restricted to W has radical <1>; fix any odd-weight vector v. Every tournament in a labeled cut-switch class has in W⊕<v> the bilinear matrix
    [[B,u],[u^T+b^T,t]],
where b represents P(v,W), b(1)=1, t=q(v), and u runs through every covector on W once. The restriction B is unchanged by cuts, represents q|W, and determines the labeled switch class.

Let r=rank B and g=dim(ker B ∩ ker B^T), either 0 or 1. Thus g=1 iff B1=0, possible only n=0 mod4. Set C=0,H=0 when g=1. When g=0, set d=r-s, C=2^(2d-1) and
    H=(C + ε 2^d [n=2 mod4])/2,
where ε=+1 for n=0,2 mod8 and −1 for n=4,6 mod8. Then exact rank populations:
    rank r   : H
    rank r+1 : 2(2^r-C)+(C-H)
    rank r+2 : 2^N-2*2^r+C.
The extra g bit is indispensable to the even-order border calculation; it distinguishes empty versus nonempty common border space.

## Proof
For rank not to increase by two or one, the column u must lie in col B and u+b in row B. Their intersection is an affine coset; it exists iff b annihilates ker B∩ker B^T. Because b(1)=1, it is empty exactly when g=1. Then the two affine spaces are disjoint, each size 2^r, yielding the histogram. If g=0 the intersection has size 2^(2r-N)=C.
Inside this intersection choose z with Bz=u. The condition u+b∈row B is precisely P(k,z)=P(k,v) for all k∈K=ker B, since Bk=0. Hence x=z+v lies in K^perp_P and has odd weight. Schur scalar t+(u+b)^T z equals q(z+v)=q(x). It is independent of z modulo K. K is a totally singular even subspace; the quotient K^perp_P/K is nondegenerate of dimension 2d with original split sign ε. The odd-weight condition is P(1,x)=1 and descends to a nonzero linear functional on this quotient because g=0 implies 1∉K. For any nondegenerate binary quadratic form Q with sign sum ε2^d and linear functional P(a,x), the signed sum on P(a,x)=1 is half [ε2^d−(-1)^Q(a)ε2^d] by translation. With a=1, Q(1)=n/2 mod2, this yields exactly H zero values. The elementary border elimination then gives all ranks as stated.
Every representative B of q|W extends by any u; when g=1 it factors through W/<1>, with q vanishing on the radical and quotient having split sign ε. Thus the full rank formula from the earlier kernel census also counts switch classes by r,g: count all B of rank r, subtract those from the nondegenerate quotient to get g=0.

## Replay
Exhaustive labeled switch classes of n=2,4,6 and 2,048 deterministic sampled root-source classes at n8, every switch of every sampled class. 3,081 classes, 294,978 masks, all exact histogram matches. At n4 there are six classes r3,g0 and two classes r2,g1. For n8 both g values occur at ranks4,5,6 in the sample. Thus the even and odd layers really obey distinct recursion rather than copying an odd-order formula into an even model.

## Archive roots
- [Cycle parity odd-even entropy polygon](https://github.com/eliottcassidy2000/math/blob/9e776ff401f25b6ec1bc9d86b21da36b5ff17dd0/research/tournament-cycle-parity-odd-even-entropy-polygon.md): even hyperplane carries a marked radical absent from the odd full-space core.
- [Hamilton endpoint quadratic switching](https://github.com/eliottcassidy2000/math/blob/9e776ff401f25b6ec1bc9d86b21da36b5ff17dd0/01-canon/theorems/THM-5139-the-endpoint-graph-of-a-switching-class-hamiltonian-cycle-parity-and-h-mod-four-are-quadratic-on-switching-classes.md): one quadratic comparison survives within a switch class, now for binary rank.
- [Loneliness tournament gauges](https://github.com/eliottcassidy2000/math/blob/9e776ff401f25b6ec1bc9d86b21da36b5ff17dd0/04-computation/lrc_loneliness_tournament_gauges_s507.py): an additional gauge bit is needed only when a coordinate becomes globally radical.
This matches the user's odd/even tournament axis and complements Hadamard's global order-four obstruction. Not an unlabeled class census or Chan–Pak proof.
