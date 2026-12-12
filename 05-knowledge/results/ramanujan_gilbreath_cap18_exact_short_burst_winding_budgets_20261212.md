# Exact short-burst winding reads and the odd/even three-site obstruction

Use [Nemenyi's cyclic burst setup](https://github.com/eliottcassidy2000/math/commit/7b12e1e40f56917abf34bd7c51fd75a38f9022f0): m columns per side, L=4m site indices per lane, total 4L. A chosen read bank faces a known cyclic interval of b erased physical sites and one additional wrong read. The needed inter-sector distance is three. Here are the exact budgets for every b.

| Burst b | Minimum probes (general m) | Literal 128-site board (m=8) |
|---:|---:|---:|
| 0 | 6m | 48 |
| 1, 2 | 8m | 64 |
| 3 | 10m if m odd, 10m+2 if m even | 82 |
| 4 through L | 12m | 96 |
| L+1 | 16m | 128 |
| L+2 or more | impossible | impossible |

In fact for **any** b from 4 through L and distance d in {1,2,3,4}, the unique type of optimal bank is exactly d full sides, costing 4md. All of this is the linear winding read, not a height or arithmetic result.

## Paired positions and the medium-burst plateau

Use the [side distance formula](https://github.com/eliottcassidy2000/math/commit/417dad4010a24efcf017a1ba1b2daeef37097b5d): in a column the two antipodal pairs are lanes {0,2} and {1,3}; the side contribution is the minimum number of surviving complete pairs in any of its columns. The total adds the four sides. Unpaired probes never help and may be omitted. An inactive side can be entirely unprobed. An active side is either full (baseline two, cost 4m), or partial (baseline one). A partial side with n single-pair columns, 1≤n≤m, costs 4m−2n. Call those n columns weak. On collapsing the antipodal coordinates modulo 2L, each weak column has a single vulnerable mark at one of its two possible positions. A burst b≤L cannot hit a column twice; it kills a partial side exactly when it hits one of that side's marks.

For b≥4 a full side contributes exactly one, since every burst hits every side. A partial side's n marks have distinct positions of one residue mod four, so successive cyclic gaps are at least four. The total number of starts hitting at least one mark equals the sum of the smaller of b and each gap. This is at least b+4(n−1): if some gap is at least b use that gap and the other lower bounds, and otherwise the sum is 2L, which is at least the stated bound. Thus the expected contribution of a partial side is at most 1−n/(2m), its probe cost divided by 4m, with strict inequality for b>4. This gives the sharp global lower bound 4md. At b=4, equality also forces minimum distance to equal the mean, so the number of weak marks in every length-four interval is constant. The mark set must then be invariant under step four. Each nonempty such orbit has 2m marks on one side, whereas each partial side has at most m; hence no partial sides can occur at equality. Nemenyi's proof supplies the L+1 and longer rows.

## The parity jump at b=3

For zero burst, distance d costs at least 2md by the baseline formula. For any nonempty burst some baseline-minimum column can be hit on an active side, so the baseline must be at least four to guarantee three. Two full opposite sides attain that lower budget 8m for b=1 and 2, since no such burst meets both.

For b=3, a baseline-four bank can lose at most one side point per burst. If it has two full sides, or one full side and two partial sides, it fails: every point belonging to a different side is within cyclic distance two of a position of a full side. The other baseline-four case has four partial sides. Its weak marks must have cyclic spacing at least three: marks on different sides otherwise fail jointly, and marks on the same side are at least four apart. At most floor(8m/3) marks fit, giving probe cost at least 16m−2 floor(8m/3)>10m. Thus no solution costing at most 10m can come from baseline four.

At baseline five, the cost floor is 10m. Two full sides and one partial side cannot work: any weak mark of the partial side is contained in a cyclic three-site interval also hitting both full sides (the three side residues occur in some cyclic run of three). The remaining possibility at the floor is one full side and three wholly weak sides. Place the full side at residue zero mod four. For each block of four consecutive positions in the collapsed 2L-cycle, denote the vulnerable mark indicators at residues 1,2,3 by x₁,x₂,x₃. A three-burst must not lose three sides. The prohibited pairs are the adjacent x₁,x₂, then x₂,x₃, and then x₃ and the next block's x₁. The first two constraints come from three-site intervals meeting the full side before or after the pair, respectively; the last one crosses the next full-side site. The interval with residues 1,2,3 alone is then automatically safe.

Moving L sites flips every weak mark's indicator, since the two complete-pair choices are L apart in the collapsed circle. Therefore every prohibited pair must have opposite indicators: neither 11 nor its translate 00 is allowed. In this cycle of 6m indicators, alternation across the half-turn of 3m edges is possible exactly when m is odd. This attains 10m for odd m. For even m, make one weak column full, costing two more probes. The two positions of that column are deleted from the conflict cycle, leaving two paths exchanged by the half-turn. Alternate on one path and take the complement on the other. This gives distance three with 10m+2 probes. Below that cost the only extra possibility, 10m+1, adds a useless unpaired probe, so the even-case bound is sharp.

## Exact replay

Checks the construction for m=1,...,16 and exhausts the useful banks for m=1,2, including all pertinent burst lengths.

```js
function prof(m,A,b){
 const L=4*m,N=4*L,out=[];
 for(let t=0;t<N;t++){
  const live=i=>A[i]&&(i-t+N)%N>=b;
  let d=0;
  for(let s=0;s<4;s++){
   let f=2;
   for(let j=s;j<L;j+=4)f=Math.min(f,Number(live(j)&&live(j+2*L))+Number(live(j+L)&&live(j+3*L)));
   d+=f;
  }
  out.push(d);
 }
 return out;
}
function build(m){
 const L=4*m,N=4*L,A=Array(N).fill(false);
 for(let j=0;j<4*m;j+=4)for(let l=0;l<4;l++)A[j+l*L]=true;
 // At residue 0 the first side is full. Remove one vertex and its
 // opposite-lane partner from the weak-site conflict cycle when m is even.
 const h=3*m,marks=Array(2*h).fill(null),cut=m%2?null:0;
 if(cut===null){for(let j=0;j<2*h;j++)marks[j]=j%2===0;}
 else for(let j=1;j<h;j++){marks[j]=j%2===0;marks[j+h]=!marks[j];}
 for(let j=0;j<2*h;j++){
  const pos=4*Math.floor(j/3)+(j%3)+1;
  if(marks[j]!==false)A[pos]=A[pos+2*L]=true;
 }
 return A;
}
for(let m=1;m<=16;m++){
 const L=4*m,N=4*L,A=build(m);
 if(A.filter(Boolean).length!==10*m+2*(1-m%2)||Math.min(...prof(m,A,3))!==3)throw Error("small burst");
 const F=Array.from({length:N},(_,i)=>i%4<3);
 for(let b=4;b<=L;b++)if(prof(m,F,b).some(x=>x!==3))throw Error("full sides");
}
// Exhaust all useful banks at small m. An inactive side can be omitted;
// each active column has either the first pair, the second, or both.
for(const m of [1,2]){
 const L=4*m,N=4*L;const min=Array(L+5).fill(Infinity);
 const options=[];
 for(let s=0;s<4;s++){
  options[s]=[[]];
  for(let a=0;a<3**m;a++){
   let x=a,R=[];
   for(let j=0;j<m;j++){const c=x%3+1;x=Math.floor(x/3);const p=s+4*j;
    if(c&1)R.push(p,p+2*L);
    if(c&2)R.push(p+L,p+3*L);
   }options[s].push(R);
  }
 }
 for(const a of options[0])for(const b of options[1])for(const c of options[2])for(const d of options[3]){
  const W=[...a,...b,...c,...d],X=Array(N).fill(false);for(const i of W)X[i]=true;
  for(let z=0;z<min.length;z++)if(W.length<min[z]&&Math.min(...prof(m,X,z))>=3)min[z]=W.length;
 }
 const expected=[6*m,8*m,8*m,10*m+2*(1-m%2),...Array(L-3).fill(12*m),16*m,Infinity,Infinity,Infinity];
 if(min.join()!==expected.join())throw Error("table "+m+" "+min);
}

```
