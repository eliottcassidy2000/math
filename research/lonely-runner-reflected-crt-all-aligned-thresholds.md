# Reflected CRT tensors at every aligned threshold

The [reflected two-speed formula at threshold 1/q](https://github.com/eliottcassidy2000/math/blob/802e18e2bc6a3044ae7d91c356c17513bf479d25/research/heraclitus-lonely-runner-reflected-two-speed-crt-smith.md) extends to every threshold m/q. After quotienting by reflection, each allowed column is the complement of a **path interval**, hence itself a cyclic interval on the *orbit* rows. This recovers the one-cyclic-factor phenomenon of the [interval winding law](https://github.com/eliottcassidy2000/math/blob/1c49acc65698fad01d129d78b1eeea2a65bc5ff7/research/littlewood-crt-interval-winding-and-cyclic-parity-readout.md), but only for this special two-speed composition; arbitrary two-speed intersections can have noncyclic torsion.

## Exact formula

Take coprime integers 3≤q<r, and the two speeds 1 and v where v≡−1 mod q and v≡1 mod r. In physical coordinates (t mod q,t mod r), use a one exactly where **both** times t/(qr), vt/(qr) have distance at least m/q to the nearest integer (or strictly greater in the strict version). Assume 1≤2m<q and m≥1. Set
     
    n = floor(q/2)+1,    k = 2m,
    A = m inclusive, or m+1 strict,
    B = m for odd q, or m+1 for even q.

If k≥n then the cokernel is free of rank q−n+max(0,A+B−n). If k<n then form the surviving residues
     
    S = Z/k minus the residues of [A,k) and [n−k,n−B).
     
The full cokernel has q−n free factors plus the group presented by free generators e_i, i∈S, and the single relation
     
    Σ_(i∈S) floor((n−1−i)/k) e_i = 0,
     
where 0≤i<k is the chosen representative. An empty or zero relation kills nothing; otherwise it removes one free generator and adds cyclic torsion of order the gcd of its nonzero coefficients. The formula is independent of the second CRT size r in the stated range. Dropping the marked column y=0 gives the same formula as the strict threshold.

## Proof

Relabel row x=t mod q by z=r⁻¹x mod q. For each nonzero physical column y=t mod r, write t=y+rj. The first speed excludes the k consecutive residues z in the block centered between the two rows s−1 and s, with s=r⁻¹y mod q (the excluded indices j run from −m through m−1 cyclically). The second reflects z to −z while keeping y fixed. Thus an entire reflection orbit is excluded if **any** member lies in that block. The reflected orbit path is 0,1,…,n−1; since a cyclic interval projects to a connected path, the image of the excluded block is an interval. All starts occur since 1,…,r−1 exhaust residues mod q.

The projected excluded blocks are exactly:
- The full length-k sliding windows on the path, if k≤n.
- The prefixes of all lengths m+1,…,min(k,n).
- The suffixes of all lengths B,…,min(k,n).

An arc not meeting an end orbit cannot turn and has unchanged length k. For the end at 0, a k-arc through 0 reaches on either side a maximum distance between m and k−1, capped at n−1. Every intermediate maximum occurs by splitting its other k−1 vertices between both sides. Thus its folded prefix lengths are exactly the listed range. The other end behaves identically if q is even. If q is odd, the turn lies across the edge joining two representatives of the last orbit: an arc through that edge splits k vertices into two arms, with maximum arm length ranging from m to k−1. Arcs containing just one of these end representatives take the direct route with no turn and can attain the upper endpoint min(k,n). This gives the stated B and the full suffix range. If the arc meets both ends the image is the whole path, already in the list. In column y=0 the closed-interval test excludes the short centered block of length 2m−1, giving a prefix of length m. Under the strict test it excludes length 2m+1, giving a prefix of length m+1 already listed.

The reflection-invariant row sublattice is primitive, with basis given by indicators of the orbits. This contributes q−n complementary free factors. In the orbit coordinates a column is U minus its excluded block, where U is the all-ones vector. If k≥n then nested prefix columns span precisely e_A,…,e_(n−1), and suffix columns span e_0,…,e_(n−B−1). Between them remain max(0,A+B−n) free generators. If k<n the sliding column differences generate exactly e_i−e_(i+k) for 0≤i<n−k, giving a free quotient on row residues mod k. The nested prefix and suffix differences kill the two marked residue sets above. One remaining sliding column has coefficient count_i−1 = floor((n−1−i)/k) on each surviving residue. This proves the full integral formula.

## An unbounded rank increase when the allowed entries shrink

Let q=6u−1 for any u≥2 and use inclusive thresholds. Tightening from u/q to floor(3u/2)/q raises the rational rank from 2u+1 to 3u, an increase of u−1, even though the chart only loses ones. Indeed n=3u; at m=u the surviving residues are 0,…,u−1 and their sole relation has every coefficient 1. At the higher threshold the orbit quotient vanishes: if u is even then k=n and A+B=n; if u is odd then k=n−1 and only residue 0 survives with coefficient 1. All ranks are equal to their rational counterparts over every field in this family. As a separate torsion example at q=41, the inclusive torsion orders for m=1,2,3,4,5 are 10,5,3,2,2. Neither phenomenon is monotonicity of existence of a witness: the common good-time set still decreases with the threshold, and no universal continuous margin follows.

## Replay: 13,804 finite-field ranks

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),mod=(x,m)=>(x%m+m)%m;
function prediction(q,m,inclusive){
 const h=q>>1,n=h+1,k=2*m,A=m+ +!inclusive,B=m+ +(q%2===0);
 if(k>=n)return {f:q-n+Math.max(0,A+B-n),g:1};
 const dead=new Set();
 for(let i=A;i<k;i++)dead.add(i%k);
 for(let i=n-k;i<n-B;i++)dead.add(i%k);
 const live=Array.from({length:k},(_,i)=>i).filter(i=>!dead.has(i));
 const g=live.reduce((g,i)=>gcd(g,Math.floor((n-1-i)/k)),0);
 return {f:q-n+live.length- +(g>0),g:g||1};
}
function matrix(q,r,m,inclusive){
 const Q=q*r;let v=1;while(v%q!==q-1)v+=r;
 let a=Array.from({length:q},()=>Array(r).fill(0));
 for(let t=0;t<Q;t++){
 let z=v*t%Q,w=Math.min(t,Q-t,z,Q-z);
 a[t%q][t%r]=+(inclusive?w>=m*r:w>m*r);
 }
 return a;
}
function rank(A,p){
 let i=0;for(let j=0;j<A[0].length&&i<A.length;j++){
 let k=i;while(k<A.length&&!A[k][j])k++;if(k===A.length)continue;
 [A[k],A[i]]=[A[i],A[k]];
 for(let t=i+1;t<A.length;t++)if(A[t][j]){
 const a=A[i][j],b=A[t][j];
 for(let s=j;s<A[0].length;s++)A[t][s]=mod(a*A[t][s]-b*A[i][s],p);
 }i++;
 }return i;
}
let count=0;
for(let q=3;q<=33;q++)for(let r=q+1;r<=q+6;r++)if(gcd(q,r)===1)
for(let m=1;2*m<q;m++)for(let inc of [true,false]){
 const {f,g}=prediction(q,m,inc),A=matrix(q,r,m,inc);
 for(let p of [2,3,5,7,11,13,17]){
  if(rank(A.map(x=>x.slice()),p)!==q-f- +(g%p===0))throw Error([q,r,m,inc,p,f,g]);count++;
 }
}
if(count!==13804)throw Error(count);
```
