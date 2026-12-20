# Arbitrary composition of large primitive excursions at the row-110 seed

**Finite exact result.** Starting with the 262,144 consecutive prime half-gaps after 3 (last prime 3,681,151), use the standard same-parity pairs with 1 and 2 fixed. Keep the endpoints and the tests at 3 and 5. Relative to the reference, split a competing tape into primitive excursions of its cumulative shift. If every nonempty excursion edits at least four gaps, the competitor has the **entire same integer row 87**, the same early wall, and therefore the same row 110 and binary row 112. There is no cap on the number of excursions. Up to **1,149** can coexist in one tape, and the covered family has about **2^1561.784** distinct tapes. Two-edit excursions are **excluded** from this theorem; the lower bounds and query costs for the other models do not change.

[The single-excursion census by Erdős](https://github.com/eliottcassidy2000/math/blob/c5a3c8d35a9969fc98d2afc50a2204879dcb895f/research/erdos-gilbreath-row110-all-primitive-wheel-excursions-mod3-5.md) supplies the catalog construction. Individual extinction is not assumed composable. For example, 101 of the 2,028 separated-by-at-most-87 candidate pairs have neighboring live discrepancies in the same update; these interactions are checked in the joint replay, not discarded.

## Why the finite replay handles arbitrary combinations

1. A flip changes a raw half-gap by 2, so the reconstructed position changes by 4. The proposed positions are obtained by maintaining this cumulative signed displacement. Zero return after a nonzero segment ends an excursion. The wheel restrictions for disjoint closed excursions are independent, since between them the proposed prime position is exactly the reference position. The decomposition is unique.
2. A primitive excursion with first and last edit indices a,b can affect only indices in [a-t,b] at depth t. Pad each catalog interval to [a-87,b] and group them into connected components of intersecting padded intervals. This uses the entire catalog, rather than a component partition that depends on the unseen flips. Distinct groups cannot contribute to the same depth-87 cone or to any earlier cell. A depth-t cell has raw ancestor interval [j,j+t]; if it sees any changes it sees them from only one group.
3. Within each component enumerate pairwise nonoverlapping **original** edit intervals. Their padded intervals may overlap freely. Replay the selected edits simultaneously. Correctness of sparse replay follows because outside the hull of current discrepancies all values equal the baseline. Enumerate all subsets, including empty, before multiplying the counts across components. No inclusion–exclusion or independent-gap box is used at an overlapping interface.
4. All 6,761 nonempty local selections rejoin by depth 87 and preserve the leading wall before rejoining. Later rows follow by equality. There are 759 components, with maximum 574 choices including empty; the sum of local maximum selection sizes is 1,149, attained independently. The number of local nonempty selections by component cardinality is 2279, 2488, 1286, 519, 170, 19 for one through six excursions respectively. The global count is the product of the local choice counts. Equality at depth 87 is a finite certification of this family, not a renewal claim on primes or a complete certificate for unrestricted mod-3-and-5 wheel data.

## Replay

Paste the following into a JavaScript runtime. It reproduces the prime prefix, wheel search and local component checks. The pair-interaction diagnostic above is supplementary; correctness uses the full component test.

```js


const N=262144,D=110,F=new Uint8Array(4000001),p=[];
for(let v=2;v<F.length&&p.length<N+2;v++)if(!F[v]){p.push(v);for(let z=v*v;z<F.length;z+=v)F[z]=1;}
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){let a=R[t-1];R.push(Uint8Array.from({length:a.length-1},(_,i)=>Math.abs(a[i]-a[i+1])));}

const delta=x=>x<3?0:((Math.floor((x-3)/2)&1)?-2:2),d=Int8Array.from(R[0],delta);

const Q=[3,5];let active=[],maxActive=0,maxShift=0,maxSpan=0,closed=0;
const counts={},pieces=[];
function allowed(i,H){const v=p[i+2]+4*H;return Q.every(q=>v===q||v%q);}
for(let i=0;i<N;i++){
 const next=[],s=d[i]/2;
 for(const {H,edits} of active){
  if(allowed(i,H))next.push({H,edits});
  if(s){
   const k=H+s;
   if(k&&allowed(i,k))next.push({H:k,edits});
   if(k&&allowed(i,k))next.at(-1).edits=[...edits,i];
   if(!k){
    const n=edits.length+1;counts[n]=(counts[n]??0)+1;maxSpan=Math.max(maxSpan,i-edits[0]);closed++;
    if(n>=4)pieces.push([...edits,i]);
   }
  }
 }
 if(s&&allowed(i,s))next.push({H:s,edits:[i]});
 active=next;maxActive=Math.max(maxActive,active.length);for(const r of active)maxShift=Math.max(maxShift,Math.abs(r.H));
 if(active.length>200000)throw Error("too many");
}


const R0=R[0];for(let t=111;t<=112;t++){const A=R.at(-1);R.push(A.slice(1).map((v,i)=>Math.abs(v-A[i])))}
function replay(edits,T=112, trace=false){
 let a=edits[0],b=edits.at(-1),v=Int16Array.from(R0.subarray(a,b+1));for(const j of edits)v[j-a]+=d[j];
 let path=[],wall=0,seed=0,binary=0;
 for(let t=0;t<=T;t++){
 if(trace){let xx=[];for(let z=a;z<=b;z++)if(v[z-a]!==R[t][z])xx.push(z);path.push(xx);}
 if(!a&&v[0]>1)wall++;
 if(t===110)for(let z=a;z<=b;z++)if(v[z-a]!==R[t][z])seed++;
 if(t===112)for(let z=a;z<=b;z++)if(v[z-a]>1)binary++;
 if(t===T)break;
 let L=Math.max(0,a-1),U=Math.min(b,N-t-2),A=R[t],B=R[t+1],l=U+1,r=L-1,w=new Int16Array(U-L+1);
 for(let z=L;z<=U;z++){const x=z>=a?v[z-a]:A[z],y=z+1<=b?v[z+1-a]:A[z+1];const val=w[z-L]=Math.abs(x-y);if(val!==B[z]){l=Math.min(l,z);r=z;}}
 if(r<l)return {death:t+1,path,wall,seed,binary};
 a=l;b=r;v=w.subarray(l-L,r-L+1);
 }
 return {death:T+1,path,wall,seed,binary};
}
pieces.sort((a,b)=>a[0]-b[0]);let P=pieces.map(x=>({x,a:x[0],b:x.at(-1)}));

let clusters=[],B=[],last=-1;
for(const x of P){if(x.a>last+87&&B.length){clusters.push(B);B=[];}B.push(x);last=B.length===1?x.b:Math.max(last,x.b);}if(B.length)clusters.push(B);

let mult={},maxGlobal=0;let total=1n, hist={}, worst=0, witness=null,bad=[],height=0, maxSelected=0;
for(const C of clusters){
 let num=1,kmax=0;
 function run(from,prev,ed,k){
 for(let j=from;j<C.length;j++){const x=C[j];if(x.a<=prev)continue;
 let z=ed.concat(x.x),v=replay(z,87);num++;kmax=Math.max(kmax,k);hist[k]=(hist[k]??0)+1;maxSelected=Math.max(maxSelected,k);
 if(v.death>worst){worst=v.death;witness=z;}
 if(v.wall||v.death>87)bad.push(z);
 run(j+1,x.b,z,k+1);
 }
 }
 run(0,-1,[],1);total*=BigInt(num);maxGlobal+=kmax;mult[num]=(mult[num]??0)+1;
}
if(p.at(-1)!==3681151 || R.some(a=>a[0]>1) || R[112].some(v=>v>1) ||
   pieces.length!==2279 || clusters.length!==759 || bad.length || worst!==87 ||
   maxGlobal!==1149 || Object.values(hist).join()!=="2279,2488,1286,519,170,19")
  throw Error("certificate failed");
console.log({mult,maxGlobal,clusters:clusters.length,hist,worst,witness,bad:bad.slice(0,10),badN:bad.length,totalLength:String(total).length,log2:Math.log2(Number(String(total).slice(0,15)))+(String(total).length-15)*Math.log2(10),maxSelected,head:String(total).slice(0,24)});
```
