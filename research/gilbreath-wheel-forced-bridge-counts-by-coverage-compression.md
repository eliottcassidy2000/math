# Counting forced wheel bridges without materializing the primorial

2026-12-16. Normalize one fixed mod-3 lane by measuring gaps in units of six. Wheel primes P are all larger than 3. Heraclitus's [greedy lift](https://github.com/eliottcassidy2000/math/blob/96d10b93140043be41ea37fbd0a1dc2934d78aab/research/heraclitus_gilbreath_minimal_wheel_bridge_low_wall_return.md) counts r! forced crossings when every one of r primes exceeds r. Here is an exact extension when a small prime covers several consecutive sites. It computes the number of **maximal** forced bridges, and the marked residue assignments that produce them, without scanning the wheel period.

## A short-window count with named residue marks

For a window of L consecutive positions numbered 0,…,L−1, split P into small primes p<L and large primes p≥L. Each chosen small-prime residue covers a mask of positions. Use a count table with one state per *union* of masks: transition by OR with one mask for the next prime, adding counts when unions coincide. If u sites remain uncovered after the small primes, the number of compatible assignments of all the large-prime residues is
     
    D(u)=Σ_(j=0)^u (−1)^j binom(u,j) ∏_(p≥L)(p−j).
     
This follows from inclusion-exclusion over the u missing sites. Their residues are distinct at every large prime, so avoiding any j of them rules out exactly j residues there. In particular D(u)=0 for u larger than the number of large primes; when equality holds D(u)=u!, since every remaining prime must hit exactly one hole. Weighting the union states by D(u) counts start phases by the Chinese remainder theorem. The maximal L with nonzero count has open shoulders on both sides, because otherwise L+1 would be possible.

The largest gap the greedy walk ever takes is then 6(L+1). This is also the smallest **ceiling** allowing an unbounded walk with arbitrary positive multiples of six below the ceiling. With this ceiling every complete passage through the wheel must use each long bridge, since only its two shoulders can cross a maximal forbidden run in one move. This does not find an optimal small alphabet; that is a separate graph reachability problem as in [the one-letter correction](https://github.com/eliottcassidy2000/math/blob/5bd9917174365a8d6f59271a67b275dd078c985a/research/littlewood-gilbreath-wheel-single-added-gap-30-not-24.md). The shortest all-open-run problem is the [Jacobsthal function](https://hagedorn.pages.tcnj.edu/files/2022/08/Jacobsthal.pdf) on the normalized wheel; here the extra observable is the **count and structure** of attaining starting phases, not a claim about maximal gaps between actual primes.

## Extended exact counts

The rows are all primes from 5 through the indicated final prime.

| Last prime | Longest closed run L | Mandatory raw cap | Maximal bridges per full wheel turn |
|---|---:|---:|---:|
| 11 | 3 | 24 | 6 |
| 13 | 4 | 30 | 24 |
| 17 | 6 | 42 | 24 |
| 19 | 8 | 54 | 24 |
| 23 | 9 | 60 | 480 |
| 29 | 11 | 72 | 1,440 |
| 31 | 13 | 84 | 2,880 |
| 37 | 16 | 102 | 2,160 |
| 41 | 19 | 120 | 1,440 |
| 43 | 22 | 138 | 720 |
| 47 | 26 | 162 | 720 |

Each row from 29 through 47 has precisely six large primes and every feasible small-prime assignment at the longest window leaves exactly six holes. The numbers of feasible small-prime assignments are 2,4,3,2,1,1 respectively. For the last row the unique cover offsets modulo 5,7,11,13,17,19,23 are (0,2,7,6,4,3,1). They leave the six positions (8,11,12,13,14,17), filled bijectively by 29,31,37,41,43,47 in any order. For the row ending at 43 the corresponding offsets are (3,0,5,4,2,1) and the holes are (6,9,10,11,12,15). The counts of mandatory bridges **decrease** across several progressively wider wheels; the count is not monotone with the cap.

```js
function c(P,L) {
 const low=P.filter(p=>p<L), high=P.filter(p=>p>=L);
 let S=new Map([[0,1n]]);for(const p of low){let T=new Map();const mm=new Uint32Array(p);for(let i=0;i<L;i++)mm[i%p]|=1<<i;
 for(const [a,n] of S)for(const b of mm){let m=(a|b)>>>0;T.set(m,(T.get(m)||0n)+n);}S=T;}
 const pop=a=>{let c=0;while(a){a=(a&(a-1))>>>0;c++;}return c;};
 const D=Array(high.length+1).fill(0n);
 for(let u=0;u<D.length;u++){let C=1n;
 for(let j=0;j<=u;j++){let prod=high.reduce((x,p)=>x*BigInt(p-j),1n);D[u]+=(j&1?-C:C)*prod;C=C*BigInt(u-j)/BigInt(j+1);}
 }
 let N=0n;for(const [m,a] of S)N+=a*(D[L-pop(m)]??0n);
 return [N,S.size];
}
function record(P,Lmax=25){let value=0n, L=0,states=0;for(let l=1;l<=Lmax;l++){let [n,s]=c(P,l);if(!n)return [L,value.toString(),states,s];L=l;value=n;states=s;}throw Error("max");}
const P=[5,7,11,13,17,19,23,29,31,37,41,43,47];
const expected=[[1,"1"],[2,"2"],[3,"6"],[4,"24"],[6,"24"],
 [8,"24"],[9,"480"],[11,"1440"],[13,"2880"],[16,"2160"],
 [19,"1440"],[22,"720"],[26,"720"]];
for(let i=0;i<P.length;i++){
 let got=record(P.slice(0,i+1),28).slice(0,2);
 if(JSON.stringify(got)!==JSON.stringify(expected[i]))throw Error(i);
}
```

The same compression is valid with named forbidden holes and named open shoulders: for primes greater than the span, exclude the open residues first, then replace each factor by p−a−j for a distinct open marks. For smaller primes, skip any residue class covering an open mark before taking the union. This is a finite exact complement to [the composite-hole spacing test](https://github.com/eliottcassidy2000/math/blob/28f6f16aef2b6b96728b68b835c09ede3f405086/research/gilbreath-six-twelve-sharp-composite-cover-cutoffs.md). The [cap-14 exact prime scan](https://github.com/eliottcassidy2000/math/blob/b6a9d9d827a3495865da35e34a2278caf96055ce/research/gilbreath-14-gap-wheel-next-primes-and-256-cycle-admissibility-cutoff.md) has different step costs and actual consecutive endpoints; the [wall-neutral edits](https://github.com/eliottcassidy2000/math/blob/5783a21309f4c63574d819803d44c8ff18f7ac19/research/gilbreath-cap14-independent-neutral-swaps-and-admissible-prefix.md) have a different information channel. These bridge counts assume one fixed lane and neither control a Cramér-scale gap nor assert a uniform estimate on actual prime iterated differences.
