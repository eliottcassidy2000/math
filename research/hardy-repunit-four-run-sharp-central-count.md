# Sharp central carry ceiling for four alternating runs

For a nonconstant binary residue w modulo q=2^L−1, let C(w) count ordered pairs of L-bit words (x,y) with x+y=w mod q and total Hamming weight L, divided by 2^L. If w has two cyclic one-runs and two zero-runs, then **C(w)<7/36**. The supremum is sharp: the run lengths (1,N,N,N) tend to it. This resolves all lengths at the first multi-run stratum, not three or more runs of each color and not a prime estimate.

## Exact four-run transfer

Use the [one-short-run calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/2516b3e06b6a1fd6919903f9ea63b9e4a3382229/abstract-concepts/repunit-central-carry-one-short-run-exact-limit.md), but keep every run boundary marked. At a run of length u, track whether the entering carry is at its target or opposite; the next run's target is reversed. The reset construction gives trace of a product of matrices [[0,1],[B,A]] with A=Σ_(0≤j<u) 2^(−j−1) t^(±j), B=2^(−u)t^(±u), signs alternating. A same-target entrance contributes zero discrepancy and exits opposite; an opposite entrance either resets at j and exits opposite, or never resets and exits at the next target. A cyclic path's total weight is L precisely at discrepancy zero. The all-keep masks have two paths, with nonzero discrepancies since both colors occur. A cyclic carry follows from the congruence by the usual bit-addition equations (equivalently end-around carry): x+y=w+cq for c in {0,1}. Each transition with unchanged carry and opposite target has one bit pair, each first reset has one, and once at target both bit choices are possible. Dividing by 2^L gives exactly the matrix weights.

With lengths (a,b,c,d) in cyclic order, the trace is the product of all four A's, plus terms B_i A_(i+2) A_(i+3), plus B_1 B_3 and B_2 B_4. The last two have nonzero exponent. Write the central coefficient as T+Σ S_i. Explicitly:
- T sums 4^(−(y+h))/16 over 0≤x<a, 0≤y<b, 0≤z<c, 0≤h<d with x+z=y+h.
- S_i sums 4^(−(u+j))/4 over 0≤j<length_(i+2), u+j<length_(i+3), where u=length_i (indices cyclic). In particular S_i<4^(−u)/3.

## Single minimum of length one, opposite length at least three

Rotate so a=1, and assume c≥3 (the minimum need not be unique). Then S_b=0. If b,c,d are formally unbounded in T and S_a, their sum is 1/9+1/12=7/36. Each extra term fits into an explicit truncation loss:
- If S_c contributes, then c<b; it consists of 4^(−c)/4. The discarded T layer with z=c and y+h=c has c+1 terms in the unlimited model, totaling (c+1)4^(−c)/16, at least S_c.
- When S_d contributes it needs d<c. The discarded portion of the unlimited S_a with j≥d−1 totals 4^(−d)/3, strictly greater than S_d. If S_d=0 the same discarded portion is positive.

These charges use different summands, even if their run labels overlap. The limit by taking b=c=d=N follows from geometric tail convergence and S_b+S_c+S_d→0.

## Finite certificate for all other lengths, with a uniform infinite tail

Rotate a shortest run to a. Label each length exact if at most 3, and by 4 if at least 4. Discard cases a=1,c≥3 handled above. This leaves 68 boxes. In each box evaluate the exact finite normalized count replacing each label 4 by 16. If m labels are 4, the actual central count is at most this evaluation plus

    2^(−14) + 2^(−24)/3 + m·4^(−4)/3.

For T, allow every unspecified length to be infinite. The mass added beyond length 16 at any coordinate is at most 2^(−16) (a geometric waiting tail, even if the central balance is forgotten). For each S_i with a fixed short u≤3, a newly permitted index must be j≥13; the geometric bound for all four such tails is at most 2^(−24)/3. For each S_i with an unspecified u≥4, simply add 4^(−4)/3. Thus this is a rigorous upper bound on each whole box, not merely limited-length enumeration. Exact arithmetic puts all 68 bounds strictly below 21/110<7/36. Separately, direct two-word enumeration checks the transfer identity on 270 length tuples.

```js
const M=16,D=3n<<64n;
const p=(e)=>D>>BigInt(e);
function count(l){
 let s=0n;
 for(let x=0;x<l[0];x++)for(let y=0;y<l[1];y++)for(let z=0;z<l[2];z++){
  const h=x-y+z;if(h>=0&&h<l[3])s+=p(2*(y+h)+4);
 }
 for(let i=0;i<4;i++)for(let j=0;j<l[(i+2)%4]&&l[i]+j<l[(i+3)%4];j++)s+=p(2*(l[i]+j)+2);
 return s;
}
let cases=0,max=0n;
for(let a=1;a<=4;a++)for(let b=a;b<=4;b++)for(let c=a;c<=4;c++)for(let d=a;d<=4;d++){
 if(a===1&&c>=3)continue;
 const l=[a,b,c,d],n=l.filter(x=>x===4).length;
 const upper=count(l.map(x=>x===4?M:x))+p(14)+(p(24)+BigInt(n)*p(8))/3n;
 if(21n*D<=110n*upper)throw Error(l);
 if(upper>max)max=upper;
 cases++;
}
if(cases!==68)throw Error(cases);
const wt=x=>x.toString(2).replaceAll('0','').length;
let direct=0;
for(let a=1;a<=5;a++)for(let b=1;b<=5;b++)for(let c=1;c<=5;c++)for(let d=1;d<=5;d++){
 const L=a+b+c+d;if(L>11)continue;
 const q=(1<<L)-1,w=parseInt('0'.repeat(d)+'1'.repeat(c)+'0'.repeat(b)+'1'.repeat(a),2);
 let n=0;
 for(let x=0;x<=q;x++)for(let y=(w-x+q)%q;y<=q;y+=q)if(wt(x)+wt(y)===L)n++;
 if(count([a,b,c,d])*(1n<<BigInt(L))!==BigInt(n)*D)throw Error([a,b,c,d,n]);
 direct++;
}
console.log({cases,direct,max:Number(max)/Number(D)});
```

## Archive crosswalk and novelty

- [May kernel-residue atlas](https://github.com/eliottcassidy2000/math/blob/55adc78f5d73ef4e9aebb2b9b2317e4ef57e5ac4/07-reflections/kernel-residue-trick-atlas-2026-05-30.md): the trace is the easy kernel. Distinguishing impossible two-domino central terms from genuine one-domino terms is the exclusion step; the pinned tournament triangle second moment itself does not give the carry count.
- [August tetrahedral representations](https://github.com/eliottcassidy2000/math/blob/cd4b06012de71bb38ff54bb8240c8c4b2de3adc3/07-reflections/tetrahedral-k4-representation-atlas-tournaments-xor-berggren-h1-codex-20260816.md): the same four labels have an unsigned matching shadow and a signed phase shadow. The two perfect domino tilings survive in the former but both fail the latter, since their two marked starts have the same sign. Full S4 symmetry would lose this separation.
- [November Chan–Pak carry cut](https://github.com/eliottcassidy2000/math/blob/bbbc62ce87beaa5f52147fcba3ca444b021c4d2a/05-knowledge/results/chanpak_target_carry_20261115/CARRY_CUT_LAW.md): retain the physical carry before summing free bit pairs. Here that converts each no-reset boundary into a domino deleting the next waiting-time factor; the old cut weights are not the weights in this trace.

This complements the [exact fixed-run variance minimum](https://github.com/eliottcassidy2000/math/blob/73860ed495dee00e2f0a3150814fcea953154a1e/research/hardy-repunit-carry-variance-fixed-runs-and-sharp-second-gap.md): the observable here is the atom at the center, not the second moment. It extends the prior single-short-run limit to a sharp upper bound for arbitrary length profiles with four runs. The closely related ordinary digit-sum difference problem uses noncyclic addition; see [Drmota, Kauers and Spiegelhofer](https://www.algebra.uni-linz.ac.at/people/mkauers/publications/drmota16.pdf), not a source for this cyclic extremum. Neither statistic supplies the missing simultaneous-primality estimate in the Hardy–Littlewood triangle-deficit reduction or the leading Gilbreath boundary.
