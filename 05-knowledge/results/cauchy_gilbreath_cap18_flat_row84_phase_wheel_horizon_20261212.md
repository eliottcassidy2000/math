# Flat row 84 lowers the cap-18 horizon from 894 to 865

**Exact necessary bound, not a cutoff for all height six.** An admissible cap-18 word whose site parity satisfies Δ^85 u=0 has at most **867 sites**. This lowers the upper depth of the remaining height-six branch from **894 to 865**: [Erdős's row-84 ancestry bound](https://github.com/eliottcassidy2000/math/commit/4c16a56d7face2f1bc3147752e723b7474cc3630) applies at depth 168 and later, so only depths **168–865** remain in that part of the residue model.

## From the prime wheel to repeated binary subsequences

Use the [73# wheel components](cauchy_gilbreath_cap18_global_wheel_horizon_20261212.md), each split at gaps larger than 18. An admissible capped word embeds as an increasing subsequence of one component by CRT, regardless of which intervening coprime sites it leaves out. Read the parity of (p−1)/2 at each component site. Changing the component translate by the odd-half period 73# may complement all bits; the following tests are invariant under simultaneous complementation.

Write N for the number of selected sites, L for the component's number of sites, and e=L−N. If the selected site indices (zero-based within the component) are i_j, then

    j ≤ i_j ≤ j+e.

Over F₂, the forward operator Δ=1+S satisfies Δ^128=1+S^128. Applying Δ^43 to the assumed Δ^85 u=0 gives u_(j+128)=u_j whenever the pair fits inside the word. Thus each of the floor(N/128) full selected blocks of length 128 gives the **same** binary string. For block k that string must be a subsequence of the component's bit window

    [128k, 128(k+1)+e),

because its first selected index is at least 128k and its last index at most 128(k+1)−1+e. Consequently every pair of these windows must have longest common subsequence (LCS) at least 128. The windows are allowed to overlap; that relaxation only makes the necessary test weaker. We do not assume the test is sufficient or discard branches on a guessed parity phase.

## Certificate

Repeat the exact wheel lifting, now retaining every component of size greater than 850. Deletion only splits components, so no omitted component can hide a witness with more than 850 selected sites. At 73 this retains **1,548** component representatives. For each one, apply the bitset LCS test to every pair of full-block windows as a function of N. As N grows, each old window shrinks and the set of pairs can only increase, hence failure is monotone. The largest N not ruled out by this necessary test is **867**; 153 of the 1,548 representatives pass at N=851. No word, and in particular no literal height-six word, is claimed at 867 sites. The component that reaches the relaxation bound cannot be treated as an admissible periodic subsequence without testing the full shared-string constraint.

For an actual run starting at a prime at most 73, the [separate small-start gap](cauchy_gilbreath_cap18_global_wheel_horizon_20261212.md) already gives fewer than 867 sites.

## Replay

```js
let W=1,R=[1];
for(const p of [2,3,5,7,11,13,17,19]){
 let Q=[];for(let i=0;i<p;i++)for(const a of R){const v=a+i*W;if(v%p)Q.push(v);}
 W*=p;R=Q;
}
const a=R.findIndex((x,i)=>i>0&&x-R[i-1]>18);
let D=[],row=[];
for(let j=0;j<R.length;j++){
 const i=(j+a)%R.length,v=R[i]+((j+a)>=R.length?W:0);
 if(row.length&&v-row.at(-1)>18){if(row.length>850)D.push(row);row=[];}
 row.push(v);
}
if(row.length>850)D.push(row);

D=D.map(row=>({base:BigInt(row[0]),off:row.map(v=>v-row[0])}));let prod=BigInt(W);
for(const p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
 const next=[];let max=0,where;
 const pp=BigInt(p),w=Number(prod%pp);
 for(const {base,off} of D){
  const bm=Number(base%pp);
  for(let j=0;j<p;j++){
   const delta=(bm+j*w)%p;let start=0,prev=-1,count=0;
   const flush=i=>{
    if(count>max){max=count;where=(base+BigInt(j)*prod+BigInt(off[start])).toString();}
    if(count>850){
     const B=[],u=off[start];for(let k=start;k<i;k++)if((off[k]+delta)%p)B.push(off[k]-u);
     next.push({base:base+BigInt(j)*prod+BigInt(u),off:B});
    }
    count=0;
   };
   for(let i=0;i<off.length;i++){
    const v=off[i];if((v+delta)%p===0)continue;
    if(count&&v-prev>18)flush(i);
    if(!count)start=i;count++;prev=v;
   }
   flush(off.length);
  }
 }
 console.log([p,String(prod*pp),D.length,max,next.length,where]);D=next;prod*=pp;if(!D.length)break;
}
function lcs(A,B){
 let masks=[0n,0n],r=0n;for(let i=0;i<B.length;i++)masks[B[i]]|=1n<<BigInt(i);
 for(const c of A){const x=masks[c]|r,y=(r<<1n)|1n;r=x&~(x-y);}
 let n=0;for(;r;r&=r-1n)n++;return n;
}
function passes(a,n){
 const drop=a.length-n, blocks=Math.floor(n/128), rows=[];
 for(let k=0;k<blocks;k++)rows.push(a.slice(128*k,128*(k+1)+drop));
 for(let i=0;i<rows.length;i++)for(let j=0;j<i;j++)if(lcs(rows[i],rows[j])<128)return false;
 return true;
}
let M=850,passesAtFloor=0,maxW=null;
for(const {base,off} of D){const b=Number(base%4n),a=off.map(v=>(b+v)>>1&1);
 if(passes(a,851))passesAtFloor++;
 for(let n=M+1;n<=off.length;n++){if(!passes(a,n))break;M=n;maxW=[String(base),off.length];}
}
if(D.length!==1548||M!==867||passesAtFloor!==153)throw Error("horizon");
console.log("final",D.length,M,passesAtFloor,maxW);
function scalar(A,B){
 let d=Array(B.length+1).fill(0);
 for(const v of A){const e=d.slice();for(let j=1;j<=B.length;j++)
  e[j]=v===B[j-1]?d[j-1]+1:Math.max(e[j-1],d[j]);d=e;}
 return d.at(-1);
}
for(const {base,off} of D.slice(0,20)){
 const z=off.map(v=>(Number(base%4n)+v)>>1&1),a=z.slice(0,150),b=z.slice(128,278);
 if(lcs(a,b)!==scalar(a,b))throw Error("independent LCS");
}

```
