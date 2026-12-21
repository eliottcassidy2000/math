# One whole-wheel prime leaves exactly six absolute guards

Use the 45 actual prime prefixes starting at 3 through 199 and the [eight-gap span](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md): append eight positive hypothetical half-gaps, with total at most the actual eight-gap span. Check all eight new bottoms. A global prime-divisibility test forbids composite multiples of the chosen prime at every rank, allowing the prime itself. A named exclusion forbids a single absolute composite value at every rank.

**If exactly one whole-wheel prime is allowed, the fewest additional named exclusions is six.** The only optimal prime is 3, and its three optimal banks are
```
{25,35,49,65,77,c},   c in {115,119,121}.
```
This remains exact when the eighth endpoint is pinned. With wheel 5 instead the residual minimum is 16, and with wheel 7 it is 19. Together with the known zero-wheel 30 and two-wheel 1 endpoints, the number of named exclusions as the number of permitted whole-wheel primes increases is **30, 6, 1, 0**. This is a startup control, not a claim about infinite prime renewal.

## A small mandatory core

An unsafe tape determines a clause: the set of its absolute composite endpoints. An exclusion bank must hit that clause unless its wheel already hits a member. It is safe to discard supersets **before** inserting the wheel: if a superset survives the wheel, every subset also survives. It is not safe to erase any individual wheel-killed vertex from an edge and keep the remaining clause: the entire unsafe tape was already screened out.

[Cauchy's absolute census](https://github.com/eliottcassidy2000/math/blob/f8190270b757181a8fa5a8a5eb8622f37e0286eb/research/cauchy-gilbreath-eight-span-thirty-absolute-composite-guards.md) yields 11 one-composite forcing values and 224 further minimal clauses. Independent literal replay below agrees on both counts and obtains the same minimal composite supports after pinning. No prime other than 3 divides more than four of the 11 one-composite forcing values, so every other one-prime wheel needs at least seven exclusions, even before considering multi-composite tapes. The forced values themselves are 9, 15, 21, 25, 27, 33, 35, 39, 45, 49, 51.

After the wheel at 3, only the following clauses remain:
```
{25}, {35}, {49}
{55,65}, {65,77}, {55,77}, {77,85}, {65,91,95}
{115,119,121,125}, {115,119,121,143,145},
{115,119,121,143,155}, {115,119,121,145,155}.
```
The middle component needs two picks because it contains a triangle on 55,65,77. The only two-pick choice is {65,77}: omitting 65 forces 55 and 77 and leaves {65,91,95}; omitting 77 forces 65 and 55 and leaves {77,85}. The final four clauses have common intersection {115,119,121}, giving three choices for their one pick. These components are disjoint, so the lower bound adds and is attained. Every one of the three optima was also checked by a second direct endpoint enumerator: 146,448 accepted tapes under the cap and 75,542 under equality per bank, all safe.

For two wheel primes and one absolute exclusion the classification of [Hardy](https://github.com/eliottcassidy2000/math/blob/963c2d0584b57ebcbb456f67106f9514ec81ee1e/research/hardy-gilbreath-eight-span-forced-wheel-primes.md) supplies {3,5} with 49. The three one-composite square witnesses at 9, 25, 49 require three wheel primes if there are no absolute exclusions. Thus 6 is not an arbitrary compromise: it is the missing sharp point between two different readout mechanisms.

## Independent clause replay

Run the first JavaScript function body to construct D, and pass it as the first argument to the next. Pass D and A to the last, where A is the output of the second. R[0] is the capped census and R[1] the pinned census. Their clause keys agree. For any wheel q use H=A.forced.map(x=>[x]).concat(R[0].R.map(r=>r[0])) then retain all e for which e.every(x=>x%q!==0).
```js
const Q=8, ps=[3,5,7],P=[];for(let p=3;P.length<53;p+=2){let ok=true;for(let r=3;r*r<=p;r+=2)if(p%r===0){ok=false;break;}if(ok)P.push(p);}
const D=[];let E=[];for(let n=0;n<45;n++){if(n){let y=(P[n]-P[n-1])/2,a=[y];for(const z of E){y=Math.abs(y-z);a.push(y)}E=a;}
let S=(P[n+8]-P[n])/2, mask=[];for(let t=1;t<=S;t++){let z=P[n]+2*t;mask[t]=ps.reduce((m,p,k)=>m+((z!==p&&z%p===0)?1<<k:0),0);}D.push({n,p:P[n],S,E,mask});}return D;
```
```js
const isP=x=>{if(x<2)return false;for(let q=2;q*q<=x;q++)if(x%q===0)return false;return true;};
const forced=[], witness={}, max=Math.max(...D.map(d=>d.p+2*d.S));
function sweep(block, pin=false,seek=false){
 let total=0,fail=null;
 for(const d of D){
  let A=[];for(let j=1;j<=d.S;j++)if(!block(d.p+2*j))A.push(j);
  function rec(e,k,j,last,w,unsafe){
   if(k===8){total++;if(unsafe){fail={p:d.p,w};return false;}return true;}
   for(let i=j;i<=A.length-(8-k);i++){
    let b=A[i];if(pin&&k===7&&b!==d.S)continue;
    let x=b-last,V=[x];for(const a of e){x=Math.abs(x-a);V.push(x);}
    if(!rec(V,k+1,i+1,b,[...w,b-last],unsafe||x>1))return false;
   }return true;
  }
  if(!rec(d.E,0,0,0,[],false))return {total,fail};
 }return {total,fail};
}
for(let x=9;x<=max;x+=2)if(!isP(x)){const v=sweep(y=>y!==x&&!isP(y),true);if(v.fail){forced.push(x);witness[x]=v.fail;}}
return {forced,witness,checks:[false,true].map(p=>sweep(x=>forced.includes(x),p)),max};
```
```js
const isP=x=>{if(x<2)return false;for(let q=2;q*q<=x;q++)if(x%q===0)return false;return true;};
function collect(pin){
 const C=new Map();let total=0,cnt=0;
 for(const d of D){
  const X=[];for(let k=1;k<=d.S;k++)if(!A.forced.includes(d.p+2*k))X.push(k);
  const e=Array.from({length:9},(_,k)=>new Int16Array(d.E.length+k)),w=new Int16Array(8);e[0].set(d.E);
  function count(k,j,last,bad){
   if(k===8){total++;if(bad){cnt++;let u=d.p,v=[];for(const g of w){u+=2*g;if(!isP(u))v.push(u);}if(!C.has(v.join()))C.set(v.join(),[d.p,[...w]]);}return;}
   for(let i=j;i<=X.length-(8-k);i++){
     const z=X[i];if(k===7&&pin&&z!==d.S)continue;
     let x=z-last;w[k]=x;e[k+1][0]=x;if(!bad)for(let r=0;r<e[k].length;r++){x=Math.abs(x-e[k][r]);e[k+1][r+1]=x;}
     count(k+1,i+1,z,bad||x>1);
   }
  }
  count(0,0,0,false);
 }
 const F=[...C].map(([m,w])=>[m.split(",").map(Number),w]).sort((a,b)=>a[0].length-b[0].length);
 const R=F.filter(([m],i)=>!F.slice(0,i).some(([x])=>x.every(y=>m.includes(y))));
 return {pin,total,cnt,S:C.size,R};
}
return [collect(false),collect(true)];
```
