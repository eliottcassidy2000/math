# One distinct flip bank per shape modulo 2,268,455

At width 1,048,576 the two [fractional survivors](https://github.com/eliottcassidy2000/math/blob/23d5cf61bc5d5b43b56812d9a3f5aa23251ada6f/research/gilbreath-octic-million-width-signed-quartic-capacity.md) now pass a simultaneous composite-modulus test. For each of the two shapes \((16,320),(32,192)\) with hole start 96,768, one actual subset of distinct available slots has all the [same eight rounded slab counts](https://github.com/eliottcassidy2000/math/blob/107f2804a071acc98c1993e74d8dd86ea58f2876/research/gilbreath-octic-million-width-modular-swaps-preserve-slab-counts.md) and the four nonconstant binomial moments correct **simultaneously mod \(2,268,455=5\cdot7^2\cdot47\cdot197\)**. The old single-prime experiment could use separate subsets at different primes. This still falls short of the integer moments.

## A digit bank that does not spend earlier digits

Start with modulus \(Q=1\) and process \(p=5,7,7,47,197\) in order. Reserve disjoint pairs \((j,j+Q)\) within their respective slabs, one initially selected endpoint per pair. A swap preserves its slab count. For moment \(k=1,\ldots,4\), it adds \(\binom{j+Q}{k}-\binom jk\), an integer multiple of Q: the numerator polynomial difference is divisible by Q and \(k!\) is coprime to Q. The quotient as a polynomial in j has degree \(k-1\), with leading coefficient \(1/(k-1)!\), over any \(\mathbb F_p\) here. This holds whether or not p already divides Q. Thus starts at four distinct residues \(0,2,4,6\bmod p\) give an invertible four-by-four system after dividing out Q, by the Vandermonde determinant. With \(p-1\) disjoint choices of each type, each correction can be realized while preserving the earlier digits.

At the largest stage the swap gap is 11,515, still less than a slab width 16,384. Allocate the largest-stage pairs first, then the smaller ones, without ever touching a hole, crossing a slab, or reusing an endpoint. Fill the remaining slab quotas after all reservations. Solve each stage in increasing modulus order. The numbers of swapped pairs of the four types, in stage order, are
\[
\begin{array}{c|ccccc}
(16,320)&(0,1,2,2)&(3,4,3,2)&(6,1,0,6)&(8,35,20,21)&(52,32,65,44)\\
(32,192)&(0,1,1,3)&(0,0,4,1)&(5,2,4,5)&(44,18,36,36)&(190,7,55,192).
\end{array}
\]
The final binomial moment lists (including exact counts) are:
\[
\begin{array}{c|rrrrr}
(16,320)&45070&3137396349&151988836201269&5215358559052679991&137708696070567630798658\\
(32,192)&40926&2987141059&150294615272561&5263887315426601765&140653983121638585047395.
\end{array}
\]
The difference of each displayed positive-degree moment from the target is divisible by 2,268,455, not assumed zero. The construction is entirely in the frozen subset problem, not a prime-gap realization.

```js
function go(data,ps){
 const B=131072,S=16384,h=48384, C=(j,k)=>{j=BigInt(j);let r=1n;for(let u=1n;u<=k;u++)r=r*(j-u+1n)/u;return r};
 const [x,z,c,d]=data; const jet=c.map((_,k)=>C(B,k+1)/2n+c.slice(0,k+1).reduce((s,v,i)=>s+BigInt(v)*C(h,k-i),0n));let goal=Number(jet[0]),quota=d.slice();for(let i=0,n=goal-quota.reduce((x,y)=>x+y,0);i<n;i++)quota[i]++;
 const basin=quota.slice(),U=new Uint8Array(B);for(let j of [h,h+x/2,h+z/2,h+(x+z)/2])U[j]=3;
 let stages=[],Q=1;for(let p of ps){stages.push({p,Q,R:Array.from({length:4},()=>[])});Q*=p}
 for(let {p,Q:R0,R} of stages.slice().reverse())for(let l=0;l<4;l++)for(let j=2*l;j+R0<B&&R[l].length<p-1;j+=p){
  const k=j+R0,i=j>>14;if(i!==k>>14||U[j]||U[k]||quota[i]<=0)continue;
  U[j]=1;U[k]=2;quota[i]--;R[l].push(j);
 }
 if(stages.some(({R,p})=>R.some(x=>x.length!==p-1)))return {bad:stages.map(({p,R})=>[p,R.map(x=>x.length)])};
 for(let j=0;j<B;j++)if(!U[j]&&quota[j>>14]>0){U[j]=1;quota[j>>14]--}
 if(quota.some(Boolean))throw 1;
 let got=Array.from({length:5},()=>0n);
 for(let j=0;j<B;j++)if(U[j]===1)for(let k=0;k<5;k++)got[k]+=C(j,k);
 let counts=[];
 for(let {p,Q:q,R} of stages){let P=BigInt(p),L=BigInt(q), mod=x=>Number((x%P+P)%P),wrap=x=>(x%p+p)%p;
 let M=Array.from({length:4},(_,k)=>[...R.map(r=>{let j=r[0],d=C(j+q,k+1)-C(j,k+1);if(d%L)throw 2;return mod(d/L)}),(()=>{let d=jet[k+1]-got[k+1];if(d%L)throw 3;return mod(d/L)})()]);
 for(let i=0;i<4;i++){let a=M.findIndex((r,j)=>j>=i&&r[i]);if(a<0)throw 4;[M[i],M[a]]=[M[a],M[i]];let u=1;while(wrap(u*M[i][i])!==1)u++;M[i]=M[i].map(v=>wrap(v*u));for(let j=0;j<4;j++)if(j!==i){let b=M[j][i];M[j]=M[j].map((x,k)=>wrap(x-b*M[i][k]))}}
 let w=M.map(v=>v[4]);counts.push(w);for(let i=0;i<4;i++)for(let j of R[i].slice(0,w[i])){U[j]=2;U[j+q]=1;for(let k=1;k<5;k++)got[k]+=C(j+q,k)-C(j,k);}
 }
 let V=Array(5).fill(0n), Vq=Array(8).fill(0);for(let j=0;j<B;j++)if(U[j]===1){Vq[j>>14]++;for(let k=0;k<5;k++)V[k]+=C(j,k);}
 if(Vq.some((v,i)=>v!==basin[i])||got.some((v,i)=>v!==V[i])||V.some((v,i)=>(v-jet[i])%BigInt(Q)))throw 5;
 return {Q,counts,V:V.map(String),Vq}
}
const data=[[16,320,["-20466","-1714020","-92772195","-3740958335","-119954980578"],[10484,1965,2047,2048,2048,6425,13812,6238]],[32,192,["-24610","-1372024","-47298298","-1206163514","-24401017387"],[10970,688,625,1024,1024,5489,15360,5743]]];
for(const row of data) console.log(go(row,[5,7,7,47,197]));
```
