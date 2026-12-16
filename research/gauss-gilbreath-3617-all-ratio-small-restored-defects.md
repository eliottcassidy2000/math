# At the 3617 width-eight wheel, no prefix ratio admits one or two restored misses

**Finite exact result.** Vary the normalized prefix ratio (c=C/K) over all residues for which the last full prefix mark (b=-c-5) is nonzero. Suppose 451 distinct full continuations *not including b* cover the wheel together with that prefix. Restore the marked tile (b\{1,\ldots,8\}). Either the 452 restored tiles give a perfect tiling (and the original bank is the reference coset with b deleted), or the restored tiles miss **at least three** nonzero sites and have at least three excess incidences. Both bounds concern the restored tiles, not overlap among the 451 continuations alone. The result does not claim all-ratio uniqueness: the published c=2747 exchange has four restored misses.

This extends the quantifier over ratios in [Riemann's fixed equal-ratio certificate](https://github.com/eliottcassidy2000/math/blob/ee7c523bc92c4f383b1c50dbb0f57fab84420555/research/gilbreath-3617-equal-ratio-full-minimum-uniqueness.md), while narrowing the range of restored defects. It prices a different variable from [Lagrange's fixed-ratio tile repair](https://github.com/eliottcassidy2000/math/commit/41e3ca8907883fb9d4597d5311cad5e973e4738f) and is compatible with [Hardy's six exchange templates](https://github.com/eliottcassidy2000/math/commit/772a94c17befc68976c9760e70d3dd0a9cc96c00). This is a synthetic width-eight wheel, not the infinite prime array.

## Certificate

1. When b is not one of the 451 steps, restore it. Let H be the nonzero missed sites and Y the excess-hit multiset. They have equal cardinalities in every log color, and disjoint supports. H can only use the prefix sites outside the marked tile. Every nontrivial character that kills the basic tile has equal sums on H and Y. The trusted distinguished-field character with exponent 2595 is injective and excludes size one. At size two, inspect all possible y1 in the first matching color, then the distinguished character uniquely determines y2 or rejects it. The remaining five auxiliary characters from the equal-ratio certificate leave 248 records across 234 ratios.
2. For each record solve the exact binary cyclic convolution, and verify the returned solution by multiplying back modulo X^3616−1. Its kernel toggles an even number of full colors because the gcd polynomial is 1+X+...+X^7. The minimum step weight is 1696 in 27 cases and 1708 in the other 221, versus budget 452.

## A marked tile already present

We restrict the theorem to **banks not containing b**, i.e. 452 distinct tiles after restoration. This is automatic for a minimum bank: a step whose whole tile is supplied by the prefix is redundant. The restriction distinguishes the claim from a test of arbitrary nonminimal size-451 banks. All covers described in the title are understood in this marked-restoration sense.

## Exact replay (Node.js)

```js
function census(){
const p=3617,N=p-1;const A=[0,18,1,36,2085,19,2055,54];
const M=[227,227,227,2939,197299],r=[2,2,2,2314,48226],d=[85,129,209,76,117];
const X=new Int32Array(N),L=new Int32Array(p).fill(-1);for(let i=0,j=1;i<N;i++,j=j*3%p){X[i]=j;L[j]=i;}
const pow=(a,e,p)=>{let s=1;for(;e;e=Math.floor(e/2),a=a*a%p)if(e%2)s=s*a%p;return s;};
const V=X.map((_,i)=>X[i*2595%N]), IV=new Int32Array(p).fill(-1);V.forEach((x,i)=>IV[x]=i);
for(let j=0;j<M.length;j++)if(pow(r[j],N,M[j])!==1||pow(r[j],d[j],M[j])===1||A.reduce((s,i)=>s+pow(r[j],d[j]*i,M[j]),0)%M[j])throw Error('invalid aux character');
if(new Set(X).size!==N||new Set(V).size!==N||A.reduce((s,i)=>s+V[i],0)%p)throw Error('invalid prime character');
const S=M.map((m,i)=>Array.from({length:N},(_,j)=>pow(r[i],d[i]*j,m)));
const eq=(a,b,x,y)=>S.every((s,k)=>(s[a]+s[b]-s[x]-s[y])%M[k]===0);
let ratios=0, ratioH=0, candidate=0, count=0; const winners=[], cases=new Map();
for(let c=0;c<p;c++){
 const base=(p-c-5+p)%p; if(!base)continue;
 const off=[];let t=0;for(let j=0;j<8;j++){t=(t+c+(1-j%2))%p;off.push(t);}
 const F=[0,...off.slice(0,-1)].map(x=>(x-t-8*(c+5)+9*p)%p);
 const full=new Set(A.map((_,i)=>(i+1)*base%p));
 const H=[...new Set(F)].filter(x=>x&&!full.has(x)).map(x=>L[x]);ratios++;
 ratioH+=H.length;
 for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++){
   const a=H[i],b=H[j],u=a%8,v=b%8;let w=V[a]+V[b];if(w>=p)w-=p;
   for(let x=u;x<N;x+=8){if(x===a||x===b)continue;let z=w-V[x];if(z<0)z+=p;const y=IV[z];
   if(y<0||y%8!==v||y===a||y===b||(u===v&&y<x))continue;
   candidate++;
   if(!eq(a,b,x,y))continue;
   count++;winners.push([c,a,b,x,y]); const key=[...[a,b].sort((a,b)=>a-b),...[x,y].sort((a,b)=>a-b)].join(',');cases.set(key,[a,b,x,y]);
   }
 }
}
return {ratios,ratioH,candidate,count,winners,cases:[...cases.values()]};}
function weights(cases){
const N=3616,E=[0,18,1,36,2085,19,2055,54];
const A=E.reduce((a,i)=>a|(1n<<BigInt(i)),0n),F=(1n<<3616n)^1n;
const deg=x=>x.toString(2).length;
function div(a,b){let q=0n,db=deg(b);while(a&&deg(a)>=db){const t=BigInt(deg(a)-db);q^=1n<<t;a^=b<<t;}return [q,a];}
function mul(a,b){let c=0n;while(b){const v=b&-b;c^=a<<BigInt(deg(v)-1);b^=v;}return c;}
let a=F,b=A,u=0n,v=1n;while(b){const [q,r]=div(a,b);[a,b,u,v]=[b,r,v,u^mul(q,v)];}
if(a!==255n)throw Error('gcd');const [K,z]=div(F,a);if(z)throw Error('kernel');
if(div(mul(u,A)^255n,F)[1])throw Error('Bezout');
const out=[div(u,K)[1]];for(let i=1;i<N;i++){let w=out[i-1]<<1n;if((w>>3609n)&1n)w^=K;out.push(w);}
const base=[[],[],[],[],[],[],[],[]].map((_,j)=>{let q=0n;for(let k=j;k<N;k+=8)q|=1n<<BigInt(k);return q;});
function divideMask(list){let q=0n;for(const x of list)q^=1n<<BigInt(x);return div(q,255n);}
let lowest=N, hist={}, detail=[];
for(const [c,...L] of cases){
 const [q,r]=divideMask(L);if(r)throw Error('colors');
 let w=base[0],h=q;while(h){const s=h&-h;w^=out[deg(s)-1];h^=s;}
 let syn=0n;for(const j of L)syn^=1n<<BigInt(j);
 if(div(mul(w^base[0],A)^syn,F)[1])throw Error('failed inverse');
 const W=base.map(v=>(v&w).toString(2).replace(/0/g,'').length);
 const sum=W.reduce((s,x)=>s+Math.min(x,452-x),0), parity=W.filter(x=>x>226).length%2;
 const y=sum+(parity?Math.min(...W.map(x=>Math.abs(452-2*x))):0);
 hist[y]=(hist[y]??0)+1;if(y<lowest){lowest=y;detail=[];}if(y===lowest)detail.push([c,...L]);
}return {lowest,hist,detail};}
const d=census(),w=weights(d.winners);
if(d.ratios!==3616||d.ratioH!==28840||d.candidate!==5302450||d.count!==248||JSON.stringify(w.hist)!=='{"1696":27,"1708":221}')throw Error(JSON.stringify(w.hist));
console.log(d.count,w.hist);
```
