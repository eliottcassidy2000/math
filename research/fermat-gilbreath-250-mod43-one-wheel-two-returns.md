# Modulus 43 transfers to the 250-gap guard with a single wheel prime

For the actual 250 gap ending at 387,096,383, retain the two outer primes at raw offsets −30 and +250 (387,095,549 and 387,101,243), and the ordered source residues mod **43** with oddness supplied, equivalent to mod 86. Keep strict ordering. Then either a uniform mod-three check alone or a uniform mod-five check alone suffices for both local cap-four return profiles, with **no anchor on either endpoint of the large gap**.

The mod-three filter gives 14 raw lifts and nine distinct ordered pairs of depth-229/depth-230 rows; the mod-five filter gives 70 lifts and 52 distinct row pairs. This differs from [Ramanujan's shorter mod-52 two-row certificate](https://github.com/eliottcassidy2000/math/blob/566e959c8e6ab2ced34fdf3f9017dd6b8077deab/research/ramanujan_gilbreath_250_guard_two_endpoints_mod52.md): many different high and low entries can be retained, but no candidate has a hot-depth column higher than the actual row at any column checked. In the observed strip the actual last-hot depth measured from base 229, plus one, has nonzero word (6,4,4,4,1,2) at +224…+229. By [Heraclitus's profile recurrence](https://github.com/eliottcassidy2000/math/blob/9384a29b1197bcf427e8eebbafcd1ccb4e23cde3/research/heraclitus_gilbreath_248_endpoint_checksum_and_250_guard_frontier_20261215.md) every one of the 81 minimum 12-cell profiles returning to depth 229 and every one of the 91 minimum 11-cell profiles returning to depth 230 works throughout the corresponding local arithmetic fiber. Finite boundaries matter: from base 229, only ending columns +199 onward are supplied by these raw endpoints; at deeper rows the leftmost available column moves right. This is a local certificate, not a claim for the 100,000-column continuation under altered raw lifts.

The smaller odd modulus **41** does not work with these endpoints even with both mod-three and mod-five filters. Replace just the anchor-relative source at offset 0 by its value minus 246 (three units of 82). This is allowed because the source isn't a fixed outer anchor, but the cell at depth 230, offset +230 rises to 32, outside the original profile. This shows nonmonotonicity of the residue information; no claim of global minimal modulus for the 250 gap is made.

## Localize the mod-three wheel

Exactly these nine raw positions suffice to reproduce the same 14 raw lifts:
```
−4, −2, −1, 0, +1, +2, +3, +147, +149.
```
They are all necessary **for the same raw lift set**, even if every other position is checked. With mod 86 the total slack quotient is three. Each of the nine lower-bound witnesses is the nondecreasing register determined by three specified unit jump slots; it has exactly one multiple of three, at the omitted check, and every other candidate constraint is met. The code below verifies the nine witnesses and exact equivalence. It does not claim all nine checks are needed for the weaker guard predicate.

```js
const profile=(()=>{
const P0=387096383,l=-30,h=250;
const p=[];for(let x=P0-7000;x<=P0+8000;x+=2){let d=3;while(d*d<=x&&x%d)d+=2;if(d*d>x)p.push(x);}
const t=p.indexOf(P0),A=p.slice(t+l,t+h+1),N=A.length,n=N-1;
if(String([A[0],A[-l-1],A[-l],A.at(-1)])!=="387095549,387096133,387096383,387101243")throw Error("anchor");
function lifts(m,allow){
 const r=[A[0]];for(let i=1;i<N;i++)r[i]=r[i-1]+1+(A[i]-A[i-1]-1)%m;
 const K=(A[n]-r[n])/m,D=Array.from({length:N},()=>Array(K+1).fill(false));D[n][K]=true;
 for(let i=n-1;i>=0;i--){let f=false;for(let k=K;k>=0;k--){f||=D[i+1][k];D[i][k]=f&&allow(r[i]+m*k,i+l);}}
 function* go(i,j,x){if(i>n){yield x.slice();return;}for(let k=j;k<=K;k++)if(D[i][k]){x.push(r[i]+m*k);yield*go(i+1,k,x);x.pop();}}
 return go(1,0,[A[0]]);
}
function test(x){
 x=x.slice();const hot=Array(N).fill(0),res=[];
 for(let d=1;d<=235;d++){
  for(let i=N-1;i>=d;i--)x[i]=Math.abs(x[i]-x[i-1]);
  if(d===229||d===230)res.push(x.slice(d).join());
  if(d>=229)for(let i=d;i<N;i++)if(x[i]>4)hot[i]=d-228;
 }
 return {hot,word:res.join("/")};
}
const named=new Set([-4,-2,-1,0,1,2,3,147,149]),ref=test(A).hot;
const g=G=>[...G];
const L=g(lifts(86,x=>x%3!==0)),M=g(lifts(86,x=>x%5!==0)),
 V=g(lifts(86,(x,i)=>!named.has(i)||x%3!==0));
if(L.length!==14||M.length!==70||V.length!==14||String(L.map(x=>x.join()))!==String(V.map(x=>x.join())))throw Error("fiber");
for(const x of [...L,...M])if(test(x).hot.some((z,i)=>z>ref[i]))throw Error("failed guard");
if(new Set(L.map(x=>test(x).word)).size!==9||new Set(M.map(x=>test(x).word)).size!==52)throw Error("row census");
const Z=A.slice();Z[-l]-=246;
if(Z.some((x,i)=>x%3===0||x%5===0||(i&&x<=Z[i-1])))throw Error("invalid alternative");
if(!test(Z).hot.some((z,i)=>z>ref[i]))throw Error("missing mod41 failure");
const J=[[-4,-4,-1,148],[-2,-3,-2,148],[147,-3,-1,146],[149,-3,-1,150],[-1,-3,0,148],[0,0,1,148],[1,1,2,148],[3,2,4,148],[2,3,3,148]];
const r=[A[0]];for(let i=1;i<N;i++)r[i]=r[i-1]+1+(A[i]-A[i-1]-1)%86;
for(const [s,...j]of J){
 const x=r.map((v,i)=>v+86*j.filter(o=>o<=i+l).length);
 if(x[0]!==A[0]||x.at(-1)!==A.at(-1)||x.some((v,i)=>i&&v<=x[i-1])||
    String(x.flatMap((v,i)=>v%3===0?[i+l]:[]))!==String(s))throw Error("minimality witness");
}
return ref.flatMap((z,i)=>z?[[i+l,z]]:[]);
})();
console.log(profile);
```
