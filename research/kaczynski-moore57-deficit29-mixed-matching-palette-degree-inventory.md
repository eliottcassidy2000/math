# Degree 57 deficit 29: joint degree inventory for the mixed hole matching

2026-12-22. Build on Hadamard's [matching reduction](https://github.com/eliottcassidy2000/math/blob/1411f8575439345beaa19f49e6628c9f36678003/research/hadamard-moore57-deficit29-k58-hole-matching-forced.md), [54–56 good labels](https://github.com/eliottcassidy2000/math/blob/da94851448f912bfe54997d47585d4a6fffa4be3/research/hadamard-moore57-deficit29-k58-two-to-four-exceptional-labels.md), and Parmenides's [clean-connector count](https://app.slack.com/archives/C0CR5PHT4LR/p1797956653459579). This is the residual degree-capped k=58, all unit deficits, nonempty mixed full-hole matching case. The new numerical and structural restrictions are:

- at least **3014** active full vertices, at least **2902** pure vertices;
- if there are 54 good labels, at least **52 double-owner vertices**, at least **50 mixed singleton mates**, and every good label owns at least **50 pure vertices**;
- if there are 55 good labels, at least **26 double-owner vertices**;
- in the 54-label case no inactive full vertex can have two good low holes; at most **five** inactive full vertices have multiple low owners.
- For every case all low edges lie among the 2–4 exceptional labels, so there are at most three low edges; the only possible full vertices with ≥3 low owners use just the exceptional labels, and there is at most one such full vertex.

No graph existence claim or complete deficit-29 exclusion follows.

## The exact inventory

Use W for active full vertices, Y=H[W,W] the hole matching, F=G[W]. Let p=|W|, d=#double-owner vertices (t=2,c=1), a=#mixed singletons in hole pairs with a double. Thus 0≤a≤d, d−a even, r=p−a−d is the even size of the pure single-single shore. The previous clean-connector proof gives total surplus E=Σ_full(t−1)_+ with E+2e(D)≤57. In particular 1≤d≤57. It follows from Hadamard and Erdős that g, the count of low labels owning at least two pure sites, is 54,55,56 and b=58−g. Their proofs also give that all these good labels are isolated among lows, each has at most one other low at distance≤2, and none is an active omitted label. The full-hole pair swap identifies the set of inactive full neighbors of every pure mate of a repeated owner i with the SAME H[i,R\W], hence that set has at most one member by no-square. For precision: if the group has ≥2 pure sites, its distinct pure mates cannot share two neighbors. Thus every pure site whose mate owner repeats has degree≥55 in F, since it has exactly one low neighbor and at most one inactive full neighbor. There are at most b pure sites whose mate owner occurs once. Other pure sites have degree≥54 by the all-neighbor charge. Both endpoints of mixed pairs have degree≥52, and both double-double endpoints degree≥50, using Riemann's inequality q≤2(t_x+t_y)−1+d_F(x) for a hole pair.

Girth imposes Σ_{v∈W}deg_F(v)^2≤p(p−1): at every vertex its radius-two tree accounts for 1+Σ_{u∼v}deg_F(u) distinct vertices; sum. The refined lower bound therefore gives
```
3025p −117a −525d −109b ≤ p(p−1).              (1)
```
This counts the high degree of both mixed endpoints (not only their singleton) and needs only one nonrepeated label exception per pure mate. No Cauchy relaxation is needed.

A pure site has at most one double-owner ordinary neighbor (spare port), and at most one ordinary mixed-singleton neighbor by reflecting the hole pair (the pure/full commutator has no correction on pure rows, as proved in Riemann's split). Thus its pure-shore degree is at least53 for all but b sites and at least52 otherwise. Girth on the pure shore gives
```
2809r −105b ≤ r(r−1).                        (2)
```

Double-owner W vertices have all ports simple, so no ordinary adjacency to another double-owner W vertex. Every singleton W vertex can serve at most one double. The demands of the d double sites give
```
50d+2a ≤ p−d,      50d+a ≤ r.                 (3)
```
The second inequality subtracts at most a edges to mixed singletons and demands the rest on pure sites.

Let T be the pure sites whose OWN and MATE owners both repeat. |T|≥r−2b=:s. Every x in T has ≥55 ordinary active neighbors. Singleton neighbors owned by good labels have distinct labels and avoid x's own owner, so at most g−1. Every other neighbor is either a double (at most one) or a bad-owned singleton. There are at most a+b bad-owned singleton sites (at most a mixed singletons and b singly-occurring pure owners). Each has at most g neighbors in T, since T sites sharing a good owner cannot share an ordinary neighbor. The number of T–double edges ≤ min(|T|,55d); each double has only 55 full neighbors. Therefore
```
(56−g)s − min(s,55d) ≤ g(a+b).                (4)
```
This is the joint palette and degree ledger, not just the two marginal counts. The left is increasing in s for g≤56 (for g=56 it imposes no further constraint). All comparisons use exact integers.

## Exact small inventory replay

The four scalar constraints are necessary, not sufficient. Search even p from 2502 through 3192, d=1..57, a=d mod2..d step2. These ranges follow from min ordinary degree50 and girth plus even matching order, total full count3192, and E≤57. Exhaustive loop:

```js
for(let g=54;g<=56;g++){
 let b=58-g,ans=[];
 for(let p=2502;p<=3192;p+=2)for(let d=1;d<=57;d++)for(let a=d%2;a<=d;a+=2){
 let r=p-a-d,s=r-2*b;
 if(3025*p-117*a-525*d-109*b>p*(p-1))continue;
 if(2809*r-105*b>r*(r-1))continue;
 if(52*a+50*(d-a)>p-d)continue;
 if(50*d+a>r)continue;
 if(Math.max(0,(56-g)*s-Math.min(s,55*d))>g*(a+b))continue;
 ans.push([p,d,a,r]);
 }
 console.log(g,ans.length,[0,1,2,3].map(i=>Math.min(...ans.map(x=>x[i]))))
}
```
Output:
```
g  surviving tuples  separate minima (p,d,a,r)
54   970              3014,52,50,2902
55  44241              3014,26,0,2902
56  75772              3014,1,0,2902
```
Minima are separate and may occur at different tuples. This is a small exact inventory reduction, not enumeration of actual graphs. For example g=54 forces at most E−d≤5 inactive multiple-owner full sites.

## A uniform good-class floor at g=54

At g=54, s=r−8≥2894. Every x in T has at least53 pure neighbors, and if none has a bad owner then it sees **each of the other 53 good labels**, exactly once. At most b·56=224 sites of T can be adjacent to a bad-owned pure site (at most b such sites, each with one low neighbor). Fix a good label i and let m_i be its number of pure sites. Among T sites, those not in the exceptional 224 must either own i or touch one of its pure sites. Each i-site has at most53 T neighbors, all with distinct good owners other than i. Hence |T|≤224+54m_i. Thus m_i≥ceil((2894−224)/54)=50. The argument does not assume the omitted label or a good group's mate label is constant.

If an inactive full site z has H holes to two distinct good labels i,j, by the pure/full commutator its actual neighbors include the pure mates of every i-site and every j-site. The two groups are disjoint: the hole swap is a bijection. This would give≥100 actual neighbors at z, impossible. Therefore every inactive full hole column contains at most one good label at g=54. Finally a good low cannot lie on a low edge or share a full vertex with two other lows, by its at-most-one-near-low law. With b≤4 all low edges lie in a girth-five graph on at most4 vertices (≤3 edges); any triple-or-larger full owner set consists exclusively of these b exceptional lows and there is at most one such set, as two subsets of size≥3 of a four-element set intersect at least twice. 

## Archive mechanisms
- [One exceptional Zeckendorf reverse context](https://github.com/eliottcassidy2000/math/blob/450be1ac23fe578912afaae3c0d5c92d696e6740/research/zeckendorf-carry-history-one-exceptional-reverse-context.md): identify exactly which singleton context loses the extra bit. Here only the pure site's **mate** owner needs repetition for the degree55 floor.
- [Paired Mondrian witness multiplicity](https://github.com/eliottcassidy2000/math/blob/450be1ac23fe578912afaae3c0d5c92d696e6740/research/mondrian-seam-fiber-multiplicity-paired-collision-law.md): compare named fiber occupancy, rather than just support. Here the 54-label floor forces all good groups to have at least50 vertices, making two simultaneous good-hole fibers impossible.
- [Hexagonal Farey Pell balance bands](https://github.com/eliottcassidy2000/math/blob/450be1ac23fe578912afaae3c0d5c92d696e6740/research/fermat-pell-chord-extremal-hexagonal-farey-bands-and-elliptic-separation.md): distinct admissible bands have distinct exact parameter constraints. Here g=54,55,56 have sharply different forced double-owner counts.

Next priority: the 54-label case now has nearly every multiowner port active, at most five inactive overlap columns, and each repeated good fiber is large. Use this to constrain the omitted labels and actual private-port reciprocity, rather than treating the exceptional board as an arbitrary small abstract graph.
