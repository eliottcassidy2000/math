# Packing the 270-mark one-erasure library

The [sharp sixth-moment one-erasure budget](https://github.com/eliottcassidy2000/math/blob/0a2f988a9d14c30efa32aab4d2d8cd00d9d78c46/research/prouhet-sharp-sixth-moment-switches-with-prime-field-resultants.md) is 270 marks. Its library fits **434 shared slots**, or **754 disjoint writable slots if each known radix power is stripped before gcd recovery**. Literal one-erasure gcd recovery is impossible with disjoint writable supports at any width. Both widths are exact in the following finite architecture: the 14-mark switch is the normalized Gloden stencil in the linked note (translated), and each large switch is a product with step 1 and six of the explicitly certified prime orders below. No global width lower bound is claimed outside this architecture.

For the 434-slot shared layout, start all three trimmed stencils at zero. The two large step lists are:

    1,41,47,53,79,103,107
    1,23,31,43,59,137,139.

For the 754-slot writable layout, place the following at the indicated starting slots:

    292 : (1,43,53,59,89,107,109)
      0 : (1,23,31,41,79,137,139)
     25 : Gloden's 14-mark switch.

Each large support consists of its 128 distinct subset sums. The order families are disjoint within a layout. All individual step orders were certified against Gloden's divided jump by the linked prime-field resultant test (the full bound-149 table is replayed here too). In the shared layout, deleting any stencil leaves literal gcd recovery in every integer radix because the survivors start at zero. In the writable layout the supports are pairwise disjoint, but each translation by j multiplies that jump by b^j. To recover the gcd after an erasure, each surviving jump must first be divided by its known b^j. Without that normalization, erase the only zero-slot stencil: every surviving jump is even at b=2, so literal recovery fails. This is the [anchor obstruction](https://github.com/eliottcassidy2000/math/blob/f8e724e81c736e66fdaa0f478de5d1efddb76ab1/research/prouhet-literal-gcd-erasure-anchor-congestion.md).

## Exhaustive finite optimization

From the 15 certified prime orders, exactly 234 six-element choices give distinct subset sums when adjoining step 1. There are 298 unordered pairs of those choices with disjoint prime orders. Any overlapping prime order would obstruct universality for the surviving pair (take a radix equal to 1 modulo that prime), so none was missed by dropping such pairs.

For shared space the width is the maximum of the individual widths, achieved by putting their left endpoints at zero. For writable space fix the first large support at zero and translate the other two by integers d,e. Keeping a current bound W, the large pair already rules out any d with span exceeding W. If the pair spans [lo,hi], a Gloden shift must satisfy hi−W+1≤e≤lo+W−103. Those bounds account for both its left and its right end, and all in-range translations are tested for pairwise bitset disjointness. No assumption that the translated supports lie in separate intervals is made. The census yields 24 layouts at width 754 under the code's convention (first large stencil fixed, one order per unordered pair, no reflection quotient beyond that).

```js
function Q(A,B){let p=Array(Math.max(...A,...B)+1).fill(0n);for(const a of A)p[a]=1n;for(const b of B)p[b]=-1n;for(let j=0;j<7;j++){let t=p.slice(1);for(let i=t.length-2;i>=0;i--)t[i]=p[i+1]+t[i+1];if(p[0]+t[0])throw Error("powers");p=t}return p}
function det(M){const n=M.length;let prev=1n,s=1n;for(let i=0;i<n-1;i++){if(!M[i][i]){let j=i+1;while(j<n&&!M[j][i])j++;if(j===n)return 0n;[M[i],M[j]]=[M[j],M[i]];s=-s}let p=M[i][i];for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)M[j][k]=(p*M[j][k]-M[j][i]*M[i][k])/prev;prev=p}return s*M.at(-1).at(-1)}
function R(Q,l){let P=Array(l).fill(0n);for(let j=0;j<Q.length;j++)P[j%l]+=Q[j];let M=Array.from({length:l-1},(_,i)=>Array.from({length:l-1},(_,j)=>P[(i-j+l)%l]-P[(l-1-j+l)%l]));return det(M)}

const A=[0,18,27,58,64,89,101],B=[1,13,38,44,75,84,102];
const Q0=Q(A,B), table=[[23,"1",[]],[31,"3721",["61"]],[41,"167281",["409"]],[43,"1",[]],[47,"316969",["563"]],[53,"279841",["23"]],[59,"124609",["353"]],[79,"17530554409",["132403"]],[89,"326287828506721",["18063439"]],[103,"55576026034489",["7454933"]],[107,"27654066603224161",["166295119"]],[109,"34413611713101721",["185509061"]],[131,"9462597413429689",["97275883"]],[137,"21171134940247681",["145503041"]],[139,"504791625180359480209",["22467568297"]]];
const prime=x=>{if(x<2n)return false;for(let i=2n;i*i<=x;i++)if(!(x%i))return false;return true};
for(const [l,n,fs] of table){
 let x=R(Q0,l);if(x!==BigInt(n)||!prime(BigInt(l)))throw Error("norm");
 for(const s of fs){const p=BigInt(s);if(!prime(p)||p===BigInt(l)||(p-1n)%BigInt(l)===0n)throw Error("bad prime field");while(x%p===0n)x/=p}
 if(x!==1n)throw Error("missing factors");
}
const J=[];
function go(L,i,S,mask){
 if(L.length===7){J.push([L,mask,Math.max(...S),S.reduce((s,x)=>s|(1n<<BigInt(x)),0n)]);return}
 for(let j=i;j<=table.length-(7-L.length);j++){
  const p=table[j][0];if(S.some(x=>S.includes(x+p)))continue;
  go(L.concat(p),j+1,S.concat(S.map(x=>x+p)),mask|(1<<j));
 }
}
go([1],0,[0,1],0);
const pairs=[];
for(let i=0;i<J.length;i++)for(let j=0;j<i;j++)if(!(J[i][1]&J[j][1]))pairs.push([i,j,Math.max(J[i][2],J[j][2])+1]);
pairs.sort((a,b)=>a[2]-b[2]);
const C=[...A,...B].reduce((s,x)=>s|(1n<<BigInt(x)),0n);
let W=965,nopt=0;
for(const [i,j] of pairs){
 const [,,s,X0]=J[i],[,,t,Y0]=J[j];
 for(let d=s-W+1;d<=W-t-1;d++){
  const lo=Math.min(0,d),hi=Math.max(s,d+t);
  if(hi-lo+1>W)continue;
  const X=X0<<BigInt(-lo),Y=Y0<<BigInt(d-lo);if(X&Y)continue;
  for(let e=hi-W+1;e<=lo+W-103;e++){
   const L=Math.min(lo,e),width=Math.max(hi,e+102)-L+1;
   if(width>W||(((X|Y)<<BigInt(lo-L))&(C<<BigInt(e-L))))continue;
   if(width<W){W=width;nopt=0}nopt++;
  }
 }
}
if(J.length!==234||pairs.length!==298||pairs[0][2]!==434||W!==754||nopt!==24)throw Error("packing");
```

These are packing and radix-gcd results for integer switches, not a prime-weighted estimate.
