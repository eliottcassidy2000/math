# Mixed-period extinction and a two-prime coarse Gilbreath certificate

The [period-four receipt rule](https://github.com/eliottcassidy2000/math/blob/f1aefb17d5c273ec9960bcd1c2b35014482ddc54/research/euler-gilbreath-period-four-dyadic-receipts.md) works when the cyclic interior becomes zero. This also happens at periods that are not powers of two, and a repeated parity test decides it exactly. The prime-window replay then applies [Fermat's coarse endpoint method](https://github.com/eliottcassidy2000/math/blob/cb285fdf33788c06998619f77ab7aa494c9b0ec2/research/fermat-gilbreath-period-four-coarse-endpoint-certified-seams.md) without assuming that alternative completions preserve the period.

## A finite extinction test at any period

Let the cyclic core have period n=2^k q with q odd; write P=2^k. Mod 2 the cyclic absolute-difference map is 1+S, with S the shift. Since X^n−1=(X^q−1)^P over F₂ and q is odd, X+1 occurs to multiplicity exactly P. Thus the kernel of (1+S)^t stabilizes at t=P. By (1+S)^P=1+S^P, that kernel is precisely the P-periodic parity words. This uses the standard [Ducci shift-polynomial description](https://math.colgate.edu/~integers/h24/h24.pdf).

Compute the current parity profile. If it is not P-periodic, no later cyclic row is even, so the current normalized core cannot vanish. If it is P-periodic, advance P rows (or stop at the first zero row), divide every entry by two, and repeat. This determines extinction and also the final common power of two in the nonextinguishing case: after the first failed test there will never be another common factor of two in the normalized rows. The argument is valid over integers because absolute differences are homogeneous under positive scaling and have the claimed parity. If the initial range is M>0, after the first row every actual entry is at most M. After j successful tests all original unnormalized entries are divisible by 2^j, so within P ceil(log₂(M+1)) rows one either reaches zero or already has a failed test. A constant core dies in one row.

## Real prime windows, with the periodic hypothesis removed at verification

Through 20 million, with a strict period-six core, at least one repeated interior entry, both endpoints different from the periodic extension, and total gap counts 9–13, the scan finds nine windows with both unit apex and extinct core before the endpoints meet. All nine have nine gaps. Seven cores die at depth two, two at depth four. One runs from 673 to 739 with half-gaps (2,3,4,5,4,5,4,3,3), and has 28 coarse endpoint-matched completions, all with apex one, without any wheel.

The period-eight scan includes a 16-gap unit window from **12,959,351 to 12,959,533** with a 14-gap core matching period eight. Its cyclic core dies at depth 12. This is six repeated entries, not two whole periods. No period-eight two-ended word with at least 17 gaps appears in the tested range 17–19. In the named 16-gap window, replacing heights by bands of four plus parity (1 and 2 exact) and keeping the two prime endpoints permits 8,008 completions. Exactly two have a false apex (both 3), and both fail the wheel at 3.

For the nine period-six windows together with this period-eight window, the **shared wheel {3,5}** rules out every false apex. Five of the period-six windows are already certified without either modulus. No singleton bank among the primes through 47 suffices for the whole set: one false completion at 8,524,547 is rejected there only by 5, while other false completions at that same start survive 5. The replay retains the same endpoint sums but does not require period-six or period-eight structure of any relaxed completion. These are local certificates on actual consecutive-prime windows, not a method for establishing the prime-2 wall indefinitely.

```js
const N=2e7,F=new Uint8Array(N+1),P=[];
for(let p=3;p<=N;p+=2)if(!F[p]){P.push(p);for(let j=p*p;j<=N;j+=p+p)F[j]=1;}
const g=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2);
const diff=w=>w.map((v,i)=>Math.abs(v-w[(i+1)%w.length]));
function certificate(w){
 let p=w.length&-w.length,t=0,z=w.slice();
 if(!z.some(Boolean))return 0;
 while(z.some(Boolean)){
  if(z.some((v,i)=>(v^z[(i+p)%z.length])&1))return -1;
  for(let k=0;k<p;k++){
   z=diff(z);t++;
   if(!z.some(Boolean))return t;
  }
  z=z.map(x=>x/2);
 }
 return t;
}
const out=[],cases=[];
for(const m of [6,8]) for(let n=m===6?9:13;n<=(m===6?13:19);n++){
 let periodic=0,die=0,unit=0,frozen=0,example=null;
 for(let i=0;i+n<=g.length;i++){
  if(g[i]===g[i+m]||g[i+n-1]===g[i+1+((n-2)%m)])continue;
  let ok=true;for(let j=m+1;j<n-1;j++)if(g[i+j]!==g[i+j-m]){ok=false;break;}if(!ok)continue;
  let w=Array.from(g.subarray(i+1,i+m+1));
  if(Array.from({length:m-1},(_,j)=>j+1).some(d=>m%d===0&&w.every((x,k)=>x===w[k%d])))continue;
  periodic++;const t=certificate(w);if(t<0)continue;die++;
  let x=g[i],y=g[i+n-1]; for(let s=0;s<n-2;s++){x=Math.abs(x-w[0]);y=Math.abs(y-w[(n-s-3)%m]);w=diff(w);}
  let v=Array.from(g.subarray(i,i+n));while(v.length>1)v=v.slice(1).map((x,j)=>Math.abs(x-v[j]));if(v[0]!==Math.abs(x-y))throw Error("receipt");
  if(v[0]===1){unit++;if(t<n-2){frozen++;cases.push([m,n,P[i],P[i+n],t,Array.from(g.subarray(i,i+n))]);if(!example)example=[P[i],P[i+n],t,Array.from(g.subarray(i,i+n))];}}
 }
 if(periodic)out.push([m,n,periodic,die,unit,frozen,example]);
}

const qs=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>=2;};
const apex=k=>{let a=k.slice();for(let t=a.length-1;t;t--)for(let i=0;i<t;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};
function audit([m,n,x,y,t,w]){
 const B=w.map(a=>{const l=a<3?a:3+4*Math.floor((a-3)/4)+((a-3)&1);return a<3?[a]:[l,l+2]});
 const U=[];function f(i,z,a,P){
  if(i===n){if(z===y)U.push([apex(a),P.slice()]);return;}
  for(const v of B[i]){let p=z+2*v;if(p>y)continue;a.push(v);P.push(p);f(i+1,p,a,P);a.pop();P.pop();}
 }f(0,x,[],[]);
 const falseRows=U.filter(([v])=>v!==1),good47=U.filter(([v,P])=>P.every(p=>qs.every(q=>p%q!==0||p===q)));
 const extra=new Set;
 for(const [z,P] of good47.filter(([z])=>z!==1))for(const p of P)if(!prime(p)){
  for(let d=2;d*d<=p;d++)if(p%d===0){extra.add(d);break;}
 }
 return {failMasks:falseRows.map(([v,P])=>qs.map((q,i)=>P.some(p=>p!==q&&p%q===0)?1<<i:0).reduce((s,x)=>s+x,0)),m,n,x,y,t,w,members:U.length,bad:falseRows.length,q47:good47.length,bad47:good47.filter(z=>z[0]!==1).length,extra:[...extra].sort((a,b)=>a-b)};
}
const auditRows=cases.filter(k=>k[0]===6||k[1]===16).map(audit);

const six=auditRows.filter(a=>a.m===6),eight=auditRows.find(a=>a.m===8);
if(six.length!==9||six.filter(a=>a.bad===0).length!==5||
 six.some(a=>a.n!==9||a.bad47)||six.filter(a=>a.t===2).length!==7||
 !eight||eight.x!==12959351||eight.y!==12959533||eight.t!==12||eight.members!==8008||eight.bad!==2)throw Error("census");
const masks=auditRows.flatMap(a=>a.failMasks),ok=k=>masks.every(m=>m&k);
if(!ok(3)||qs.some((_,j)=>ok(1<<j))||!masks.includes(2))throw Error("wheel bank");
console.log(auditRows);


```
