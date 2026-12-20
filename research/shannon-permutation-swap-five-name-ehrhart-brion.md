# Five-name swap-ledger Ehrhart polynomial from the ordered-tree cones

The five-name polytope has **18,579,710,017,420** lattice ledgers at dilation one and normalized volume **4,692,434,419,274,447,354**. Its Ehrhart numerator also has nine distinct negative real roots. Here is the exact coefficient vector in ascending powers:
```
1, 18579710017410, 7770072365306505, 209124069883949600, 1195618196237872335, 2017843148509669848, 1086539450322766395, 170119580055869280, 5392510665304970, 8811523691010
```
The signs at −1000, −100, −10, −3, −1, −1/2, −1/10, −1/50, −1/1000, 0 are alternately negative and positive, by exact integer evaluation after clearing denominators. The degree is nine, so these nine intervals account for all roots. This does not assert real-rootedness at every chart size.

## Cone computation

Use the [ordered Cayley vertex description](https://github.com/eliottcassidy2000/abstract-structures/blob/8aca8a70affbc44fff1430e665f378c3ad02c4c6/abstract-concepts/permutation-fence-ledger-vertices-ordered-cayley.md) and [unimodular tangent cones](https://github.com/eliottcassidy2000/math/blob/0c345fa53565f047a9088401b5c879a6be1e931a/research/nemenyi-permutation-fence-face-lattice-and-delzant-basis.md). An unused pair contributes the primitive ray e_unused−e_owner; consecutive chosen merges contribute e_later−e_earlier. Each ray points into the polytope since the chosen prefix is lexicographically maximal under its own priority. The root directions do not require triangulation.

Choose one integer projection w with distinct entries on the pair coordinates. Write d_i for its value on the i-th ray at v, none zero, and D for the dimension. Apply [Brion's theorem](https://numdam.org/articles/10.24033/asens.1572/) and specialize to exp(w z). Then
```
E(t) = [z^0] Σ_v exp(t⟨w,v⟩z) / ∏_i (1−exp(d_i z)).
```
The expression is valid for positive integer t, and the right side is a polynomial so also evaluates to the correct constant term at t=0. Expand each term as (-1)^D z^(-D)/∏d_i times exp(t⟨w,v⟩z) times ∏ d_i z/(exp(d_i z)−1). Only terms through degree D are needed. The normalized volume is D! times the leading coefficient of E. The Ehrhart numerator follows by taking finite differences with (1−z)^(D+1).

There are 3,000 terms for five names. Two distinct integer projections produce the same coefficients; the identical routine reproduces the [independent four-name interval count](https://github.com/eliottcassidy2000/math/blob/56b5eca46f2b38251295e79b00485d318ffc8353/research/erdos-gilbreath-swap-polytope-ehrhart-volume.md). Dilation-one ledgers are distinct integer vectors, not individual spanning trees. This is an abstract polytope count, not an actual prime result.

## Exact replay for n=4 and 5

```js
function calc(n,wOffset=0) {
const E=[]; for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const D=E.length-1,fac=[1n];for(let j=1;j<=Math.max(n,D+1);j++)fac[j]=fac.at(-1)*BigInt(j);
const bin=(n,k)=>fac[n]/fac[k]/fac[n-k];
const W=E.map((_,i)=>BigInt(wOffset?((i*3)%E.length)-4:i));
const B=[210n,-105n,35n,0n,-7n,0n,5n,0n,-7n,0n];
const denDir=fac[D]**BigInt(D), den=denDir*fac[D]*210n**BigInt(D);
let verts=0, num=Array(D+1).fill(0n);
const r=lab=>fac[n]/[...new Set(lab)].reduce((p,k)=>p*fac[lab.filter(x=>x===k).length],1n);
function visit(lab,T,owners,val){
 if(T.length===n-1){verts++;
  const d=[];
  for(let i=1;i<T.length;i++)d.push(W[T[i]]-W[T[i-1]]);
  for(let j=0;j<E.length;j++)if(!T.includes(j))d.push(W[j]-W[owners[j]]);
  let P=[1n,...Array(D).fill(0n)], div=1n;
  for(const z of d){div*=z;const pow=Array.from({length:D+1},(_,j)=>z**BigInt(j));P=P.map((_,j)=>P.slice(0,j+1).reduce((s,x,i)=>s+bin(j,i)*x*B[j-i]*pow[j-i],0n));}
  if(denDir%div)throw "denDir";
  for(let k=0;k<=D;k++)num[k]+=((-1n)**BigInt(D))*(denDir/div)*bin(D,k)*(val**BigInt(k))*P[D-k];
  return;
 }
 const rr=r(lab);
 for(let j=0;j<E.length;j++){
  const [u,v]=E[j], a=lab[u], b=lab[v];if(a===b)continue;
  const next=lab.map(x=>x===b?a:x), o=owners.slice();
  for(let i=0;i<E.length;i++){const [x,y]=E[i];if(o[i]<0&&next[x]===next[y])o[i]=j;}
  visit(next,[...T,j],o,val+(rr-r(next))*W[j]);
 }
}
visit(Array.from({length:n},(_,i)=>i),[],Array(E.length).fill(-1),0n);
const at=t=>{const y=num.reduce((s,x,k)=>s+x*BigInt(t)**BigInt(k),0n);if(y%den)throw "not integral";return y/den;};
const er=Array.from({length:D+1},(_,i)=>at(i));
const h=er.map((_,i)=>er.slice(0,i+1).reduce((s,x,j)=>s+x*((-1n)**BigInt(i-j))*bin(D+1,i-j),0n));
if(num[D]*fac[D]%den)throw "non-integer volume";
const volume=num[D]*fac[D]/den;
if(h.reduce((s,x)=>s+x,0n)!==volume)throw "volume";
return {verts,E:er.map(String),h:h.map(String),volume:String(volume)};
}
console.log(calc(4),calc(5),calc(5,1));
const h=calc(5).h.map(BigInt);
const points=[[-1000,1],[-100,1],[-10,1],[-3,1],[-1,1],[-1,2],[-1,10],[-1,50],[-1,1000],[0,1]];
if (points.some(([p,q],j)=>(h.reduce((s,b,i)=>s+b*BigInt(p)**BigInt(i)*BigInt(q)**BigInt(9-i),0n)>0n)!==Boolean(j%2))) throw Error("root signs");
```
