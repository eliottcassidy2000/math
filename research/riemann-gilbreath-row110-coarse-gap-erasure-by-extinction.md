# Coarse raw certificate for the row-110 seed: disjoint dying perturbations

On the first 262,144 half-gaps after 3 (through prime 3,681,151), **13,574 exact raw gap magnitudes can be replaced by a four-wide band and one parity bit**. All 2^13574 completions give the **identical whole row 110**, including its binary odd-index lane, cap 2, and the two height-2 entries. Every earlier leading-wall test is unchanged. Therefore [Heraclitus's row-110 seed transfer](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) applies to every completion and certifies a full binary row by 128, with no further exact height reads.

## Why simultaneous erasures are safe

At raw index j, an isolated change can affect only [j−r,j] on row r. Compute its last nonbaseline row L, at most 110 for this truncated test. A change to its right beginning at k cannot enter the same comparison by row L+1 if k≥j+L+2: at a parent row r≤L the second change's leftmost site k−r is at least two to the right of j. After row L+1 the first change is gone. Thus selecting left to right with that separation lets each active comparison see at most one isolated perturbation. Induction on rows pastes the *exact* isolated traces, not interval upper bounds. When L is 110, separation 111 suffices since we stop at 110. In this certificate the maximum selected L is only 107, so no change survives into row 108. Starting after index 110 also keeps every pre-seed leading cone untouched.

For x≥3 retain parity and the interval [3+4⌊(x−3)/4⌋,6+4⌊(x−3)/4⌋]. There is exactly one alternative x±2. Choose the first passing index left to right, then skip by L+2 (truncated at 111). This examines 13,575 isolated alternatives; 13,574 are selected, and one candidate is rejected by the seed cap. The concrete selection uses the exact prime tape as a reference to design the mask. The claim is a certificate for *every completion of a fixed coarser record*, not that this mask can be designed online without ever using the reference.

The distinction from [Lagrange's paired-sum erasure certificate](https://github.com/eliottcassidy2000/math/blob/56fb18fde0a701dc6d085b785e6b362d55e904e6/research/lagrange-gilbreath-row110-paired-sum-erasure-certificate.md) is that the retained marks are independent per-gap bands rather than adjacent sums, and spacing depends on **actual extinction time**, not the full depth-110 cone. Neither bank is asserted optimal.

Archive parallels: [Zeckendorf named ancestry](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/05-knowledge/results/session313_zeckendorf_target_selection_20261113/PREFIX_SELECTION.md), [Rule 150 support clocks](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/rule150-all-aligned-window-lengths-exact-discrepancy.md), and [square-sum radial cuts](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/square_sum_radial_cut_gram_and_alternating_strips_20261214.md), where a named relation, rather than an area total, makes the bound.

## Runnable replay (Node.js)

```js
const N=262144,D=110,S=new Uint8Array(3900000),p=[];
for(let i=2;i<S.length&&p.length<N+2;i++)if(!S[i]){
  p.push(i);for(let k=i*i;k<S.length;k+=i)S[k]=1;
}
const a=Uint16Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2),R=[a];
for(let r=1;r<=D;r++){
  const z=R[r-1],b=new Uint16Array(z.length-1);
  for(let i=0;i<b.length;i++)b[i]=Math.abs(z[i]-z[i+1]);
  R.push(b);
}
if(p.at(-1)!==3681151||R.slice(0,D).some(z=>z[0]>1)||
  R[D].some((v,i)=>v>((i&1)?1:2)))throw Error("baseline");
function lifetime(j,x) {
  let lo=j,hi=j,c=[x];
  for(let r=1;r<=D;r++){
    const z=R[r-1],ref=R[r],l=Math.max(0,lo-1),h=Math.min(hi,ref.length-1);
    let n=[],L=h+1,H=l-1;
    for(let i=l;i<=h;i++){
      const v=Math.abs((i>=lo&&i<=hi?c[i-lo]:z[i])-(i+1>=lo&&i+1<=hi?c[i+1-lo]:z[i+1]));
      n.push(v);if(v!==ref[i]){L=Math.min(L,i);H=i;}
      if(r===D&&v>((i&1)?1:2))return -1;
    }
    if(L>H)return r-1;
    c=n.slice(L-l,H-l+1);lo=L;hi=H;
  }
  return D;
}
const bank=[];let reject=0,last=0;
for(let j=111;j<N;){
  const x=a[j];if(x<=2){j++;continue;}
  const y=((x-3)&2)?x-2:x+2,L=lifetime(j,y);
  if(L<0){reject++;j++;continue;}
  last=Math.max(last,L);bank.push(j);j+=Math.min(D+1,L+2);
}
if(bank.length!==13574||reject!==1||last!==107)throw Error(JSON.stringify({count:bank.length,reject,last}));
let seed=R[D], settled=null;
for(let r=D;r<=128;r++) {
  if(seed[0]>1)throw Error("late wall");
  if(seed.every(x=>x<=1)){settled=r;break;}
  const next=new Uint16Array(seed.length-1);
  for(let i=0;i<next.length;i++)next[i]=Math.abs(seed[i]-seed[i+1]);
  seed=next;
}
if(settled===null)throw Error("transfer");
console.log({count:bank.length,reject,last,settled});
```


## Wider bands: up to eight candidate heights per record

Instead of only testing the next eligible index, test all 212,308 indices after the initial collar having raw half-gap >2. For band width W use the bucket [3+W floor((x−3)/W), 2+W+W floor((x−3)/W)] and retain parity. Test every candidate height in that bucket. Reject a site if any alternative violates the row-110 lane cap, and use the maximum isolated lifetime among the other alternatives. Associate [j,j+min(110,L+1)] to candidate j. Earliest-finish interval scheduling maximizes the number of pairwise disjoint intervals in this sufficient certificate scheme; it is not a global optimum over all possible rewritings of the record.

| Band width | Allowed heights per marked index | Selected indices | Independent ambiguity bits | Selected lifetimes reaching row 110 |
|---:|---:|---:|---:|---:|
| 4 | 2 | 19,842 | 19,842 | 0 |
| 8 | 4 | 15,026 | 30,052 | 0 |
| 16 | 8 | 12,901 | 38,703 | 0 |

In particular the width-16 record admits 2^38703 completions, **all with exactly the same row 110**, then a binary row at 112. The tradeoff is wider bands on fewer positions. It is complementary to [Littlewood's 35,832 two-value sites](https://github.com/eliottcassidy2000/math/blob/c1ccabae0b08ee97ed22417f5ef8bc08f7fe449a/research/littlewood-gilbreath-row110-coarse-seed-by-disjoint-dying-patches.md), which remove exact reads at more positions. The entropy column measures ambiguity within each record, not the total bit length of a distributed protocol including the mask and band labels.

```js
function audit(N=262144,D=110) {
const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];
for(let i=2;i<S.length&&p.length<N+2;i++)if(!S[i]){p.push(i);for(let k=i*i;k<S.length;k+=i)S[k]=1;}
const a=Uint16Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2), rows=[a];for(let d=1;d<=D;d++){let z=rows.at(-1),b=new Uint16Array(z.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(z[i]-z[i+1]);rows.push(b);}
const end=rows[D], lane=end.some((v,i)=>!(i&1)&&v>1)?1:0;
const cur=new Uint16Array(D+1),next=new Uint16Array(D+1);
function check(j,x){let lo=j,hi=j;cur[0]=x;let c=cur,n=next;for(let r=1;r<=D;r++){
 const prev=rows[r-1], ref=rows[r];let l=Math.max(lo-1,0),h=Math.min(hi,ref.length-1),nl=h+1,nh=l-1;
 for(let i=l;i<=h;i++){let z=Math.abs((i>=lo&&i<=hi?c[i-lo]:prev[i])-(i+1>=lo&&i+1<=hi?c[i+1-lo]:prev[i+1]));n[i-l]=z;if(z!==ref[i]){nl=Math.min(nl,i);nh=i;}if(r===D&&z>(i%2===lane?1:2))return -1;}
 if(nl>nh)return r-1;
 for(let i=nl;i<=nh;i++)n[i-nl]=n[i-l];lo=nl;hi=nh;[c,n]=[n,c];}
 return D;
}
function schedule(width) {
 let candidates=[],rejected=0;
 for(let j=D+1;j<N;j++) {
   if(a[j]<=2)continue;
   const base=3+width*Math.floor((a[j]-3)/width)+((a[j]-3)&1);
   let life=0,ok=true;
   for(let x=base;x<base+width;x+=2)if(x!==a[j]){let L=check(j,x);if(L<0){ok=false;break;}life=Math.max(life,L);}
   if(ok)candidates.push([j,j+Math.min(D,life+1),life,base]);else rejected++;
 }
 candidates.sort((a,b)=>a[1]-b[1]||a[0]-b[0]);
 let read=[],end=-1;for(const q of candidates)if(q[0]>end){read.push(q);end=q[1];}
 return {width,passed:candidates.length,rejected,count:read.length,live110:read.filter(x=>x[2]===D).length, first:read.slice(0,5),read};
}
function verify(read,width){
 for(let k=0;k<4;k++){let v=a.slice();for(const [j,e,L,b] of read)v[j]=b+2*((j*(2*k+1)+k+Math.floor(j/7))%(width/2));
 for(let d=0;d<D;d++){if(v[0]>1)throw Error('early wall');for(let i=0;i<N-d-1;i++)v[i]=Math.abs(v[i]-v[i+1]);}
 for(let i=0;i<N-D;i++)if(v[i]>(i%2===lane?1:2)||(v[i]&1)!==(end[i]&1))throw Error('combined band');
 for(let i=0;i<D;i++)if(rows[i][0]>1)throw Error('original wall');
 }}
const result=[];for(const width of [4,8,16]){let v=schedule(width);verify(v.read,width);delete v.read;result.push(v);}
return {N,endPrime:p.at(-1),lane,result};
}

console.log(audit());
```
