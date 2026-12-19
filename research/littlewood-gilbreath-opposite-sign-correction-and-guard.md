# Opposite signs repair the identity, not the old Gilbreath read count

This is the rerun for the [withdrawn contraction](https://github.com/eliottcassidy2000/math/blob/5f0ec233615809f2debf9bdb3eb17792121ea4cb/research/littlewood-gilbreath-shared-source-contraction-78-anchors.md). Write the child gates as x=σ(a−b), y=τ(b−d) in ordered coordinates, with x,y nonnegative. The two-row gate is |x−y|. Its middle coefficient is −σ−τ, so the exact contraction to |a−d| requires σ=−τ. Equal signs give |a−2b+d| instead.

Replacing every genuinely contracting gate by the unconditioned outer-pair bound does not certify the full panel by the old count. I separately checked every selected shortcut against the actual literal absolute differences, then tried an offline policy that uses the shortcut only when it strictly tightens that gate's forward upper bound with the full source upper bounds. Its exact source-read budget under the reverse allowance pass is **224 gaps or 160 anchors**, not an improvement over the established **222 gaps or 160 anchors** without the shortcut. Selecting a shortcut on ties can perform much worse. These counts are for those policies, not a lower bound on all corrected contraction policies. The 78/83 and derived 57 remain withdrawn.

## Why a valid shortcut can lose information

For M=8, take source progressions a∈{1,9}, b=2, d∈{3,11}, child colors x≡7 and y≡1, and output color 2. The child colors force x=a−b and y=d−b, genuinely opposite ordered signs. The ordinary child bounds are x≥7 and y≤9, and the final output color selects y−x, giving upper bound 2. Ignoring the shared middle prerequisite after cancellation admits d−a=11−1=10; that choice of a is incompatible with x≥0 and its measured color.

If both outer parents are above b, the exact projection onto the two outer source progressions is a rectangle obtained by taking b at its smallest allowed value and imposing a≥b+x_low, d≥b+y_low. When both outer parents are below b, take its largest value and impose the corresponding upper inequalities. This preserves the child feasibility that unconditioned contraction discards. This local identity is not itself a prime-wall proof.

## Replay

~~~js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i];}rows.push(row);}
const stats=[],NINF=-10000;
for(const tie of [false,true]){
const pick=[null];
let U=a.slice(),V=null;
const upper=(a,b,c,x,y,source)=>Math.max(
 ((a-b)&7)===c ? x-b-(source&&b===0?8:0) : NINF,
 ((b-a)&7)===c ? y-a-(source&&a===0?8:0) : NINF);
for(let t=1;t<K;t++){
 const r=rows[t],s=rows[t-1],g=rows[t-2],R=new Int16Array(r.length),Y=new Uint8Array(r.length);pick.push(Y);
 for(let i=0;i<r.length;i++){
   const aa=s[i]&7,bb=s[i+1]&7,c=r[i]&7;
   let val=upper(aa,bb,c,U[i],U[i+1],t===1);
   if(g){
    const a0=g[i]&7,b0=g[i+1]&7,d0=g[i+2]&7;
    const e=(a0-b0)&7,er=(b0-a0)&7,f=(b0-d0)&7,fr=(d0-b0)&7;
    if(e!==er&&f!==fr&&((e===aa&&fr===bb)||(er===aa&&f===bb))){
      if(r[i]!==Math.abs(g[i]-g[i+2]))throw Error("invalid contraction");
      const w=upper(a0,d0,c,V[i],V[i+2],t===2);
      if(w<val||(tie&&w===val)){val=w;Y[i]=1;}
    }
   }
   if(val<r[i])throw Error("invalid upper "+[t,i,val,r[i]]);
   R[i]=val;
 }
 if(R[0]>1)throw Error("wall "+[t,R[0]]);
 V=U;U=R;
}
for(const parity of [2])for(const M of [8]){
 const mask=M-1;let A=new Int16Array(K).fill(30000),B=A.slice(),D=B.slice(),skipn=0;
 const send=(arr,i,j,c,a,b,v,source)=>{if(((a-b)&mask)===c)arr[i]=Math.min(arr[i],v+(c+b-a)/M+(source&&b===0?1:0));if(((b-a)&mask)===c)arr[j]=Math.min(arr[j],v+(c+a-b)/M+(source&&a===0?1:0));};
 for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1],g=t>1?rows[t-2]:null;
 A[0]=Math.min(A[0],Math.floor((1-(r[0]&mask))/M));
 for(let i=0;i<r.length;i++){
 if(A[i]===30000)continue;
 let aa=s[i]&mask,bb=s[i+1]&mask,c=r[i]&mask,v=A[i];
 if(g&&pick[t][i]){
 let a=g[i]&mask,b=g[i+1]&mask,d=g[i+2]&mask;
 const e=(a-b)&mask,f=(b-d)&mask,er=(b-a)&mask,fr=(d-b)&mask;
 if(e!==er&&f!==fr&&((e===aa&&fr===bb)||(er===aa&&f===bb))){
   send(D,i,i+2,c,a,d,v,t===2);skipn++;continue;
 }
 }
 send(B,i,i+1,c,aa,bb,v,t===1);
 }
 const old=A;A=B;B=D;D=old;D.fill(30000,0,rows[t-1].length+2);
 }
 let mandatory=0,fail=0;for(let i=0;i<K;i++){
 if(Math.floor(a[i]/M)>A[i])fail++;
 if(Math.floor((H-(a[i]&mask))/M)>A[i])mandatory++;
 }
 const base=a.map(x=>(x&mask)||M), Q=a.map((x,i)=>(x-base[i])/M), allow=A.map((x,i)=>x-(base[i]===M?1:0));
 const need=a.map((x,i)=>+(Math.floor((H-(x&mask))/M)>A[i]));
 const last=need.lastIndexOf(1);
 let left=0,anchors=0;
 while(left<=last){
  let E=0,B=30000,right=left;
  for(let j=left;j<K;j++){E+=Q[j];if(need[j])B=Math.min(B,allow[j]);if(E>B)break;right=j+1;}
  if(right===left)throw Error("singleton");
  left=right;anchors++;
 }
 stats.push({tie,M,mandatory,fail,skipn,anchors,left});
}
}
if(stats[0].mandatory!==224||stats[0].anchors!==160||stats[0].fail!==0)throw Error("unexpected replay");
console.log(stats);
~~~
