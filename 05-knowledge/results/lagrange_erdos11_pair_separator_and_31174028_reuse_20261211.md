# Erdős 11 certificate: 31.174028% reuse and a pairwise phase audit

**Certified lower bound in the existing reusable-prime certificate model:** C>0.31174028. This improves [Riemann's 0.31107572 certificate](https://github.com/eliottcassidy2000/math/commit/5cc1c2e17356ac20fd98204f6cd0c617def20ea1) by extending the deterministic bank from 23 to 43 phases, then averaging the remaining rows. The inherited upper bound 0.3144 is unchanged. The leading K log K modulus coefficient 2(1−C) is therefore below 1.37651944 in that model, not for unrestricted certificates or for the original problem.

A separate exact negative result: the 23-phase bank was not just stable under single-row moves. **No simultaneous change of any two phases increases that bank's union.** The audit used 1,383,511 pairs of reduced residues across all 253 pairs of rows. This is not a claim of global optimality or even three-row stability.

## The two-row separator

Let U be the union of all fixed rows, of period L. The rows to reinsert have periods m,n and phases a,b. Put ell=lcm(m,n), and let V_k(r) be the old coverage intersected with the test class r modulo k, measured as a fraction of all integers. The added coverage is
```
(1/m−V_m(a)) + (1/n−V_n(b))
   − 1_(a≡b mod gcd(m,n)) (1/ell−V_ell(CRT(a,b))).
```
The last term is necessary: the two increments are disjoint only for incompatible phases. Each V_k(r) depends only on r modulo gcd(L,k), by uniformity over the old period. Hence it suffices to vary a modulo gcd(m,lcm(L,n)) and b modulo gcd(n,lcm(L,m)); this retains all old-row interactions and the mutual compatibility. More directly, the first increment and the mutual intersection's interactions with old rows are invariant if a is changed by a simultaneous multiple of gcd(m,L) and gcd(m,n); the analogous statement holds for b. The new domains are exactly these two least common multiples.

Compute the three V arrays from the signed congruence representation of U. Each term (c,r mod l) contributes c/lcm(l,k) whenever the test phase agrees with r modulo gcd(l,k). Use denominator lcm(L,ell); every entry is integral on this scale. No expansion modulo the enormous full certificate period is necessary.

## Deterministic extension and tail

Starting with the same 23 phases, take the next 20 shortest admissible lifting periods and optimize each against all already fixed rows, breaking ties at the smallest phase. New rows (prime,period,phase):
```
113 3164 11
59 3422 1
61 3660 45
109 3924 8
257 4112 7
67 4422 2
97 4656 8
103 5253 2
241 5784 20
233 6757 0
83 6806 1
337 7077 4
157 8164 11
223 8251 0
137 9316 7
331 9930 15
101 10100 5
107 11342 1
251 12550 15
167 13861 0
```
The covered numerator and full denominator are respectively
```
21898046015199966769968990088250495004903309801811037014163835438029799114900
70629750546137294811915078349729565260202203939200340461663160583466570668400
```
The signed union has 309,821 terms. The independent-phase tail through prime one million has raw width at least S=2467406729292/10^15, by rounding each reciprocal width downward. For fixed uncovered exponents the phase draws give independent hits with these marginal widths before rounding. The Bonferroni increment is at least (1−covered)(S−S²/2). Equivalently one can couple with independently thinned hits of exactly the rounded widths and apply Bonferroni to those. The replay checks the final inequality against the decimal threshold with integers only.

## Full exact replay (Node.js)

The sieve obtains p·ord_p(2) only when it really lifts. The residues are computed as Number modulo p≤10^6 (all intermediate products are below 2^53) and BigInt modulo p². Fixed and tail rows are disjoint, including the two separate unlifted rows already present in the base bank.

```javascript

function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function mod(a,b){let x=a%b;return x<0n?x+b:x}
function inv(a,b){let u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}return u}
function crt(a,l,b,m){const g=gcd(l,m),q=m/g;if((b-a)%g)return null;const z=q===1n?0n:mod(((b-a)/g)*inv(mod(l/g,q),q),q);return [a+l*z,l*q]}
function add(terms,b,m){
 let map=new Map(terms.map(([a,l,c])=>[a+":"+l,[a,l,c]]));
 function put(a,l,c){const key=a+":"+l,r=map.get(key);if(r){const z=r[2]+c;if(z)map.set(key,[a,l,z]);else map.delete(key);}else if(c)map.set(key,[a,l,c]);}
 put(b,m,1n);
 for(const [a,l,c] of terms){let pair=crt(a,l,b,m);if(pair)put(...pair,-c)}
 return [...map.values()];
}
function best(terms,L,m){
 let g=gcd(L,m),D=L/g*m;const a=Array(Number(g)).fill(0n);
 for(const [b,l,c] of terms){
  const w=gcd(l,m),hit=c*(D/(l/w*m));
  for(let j=Number(b%w);j<a.length;j+=Number(w))a[j]+=hit;
 }
 let i=0;for(let j=1;j<a.length;j++)if(a[j]<a[i])i=j;
 return [BigInt(i),D,a[i]];
}
function coherence(bank){let T=[],L=1n;for(const [p,m,b] of bank){T=add(T,b,m);L=L/gcd(L,m)*m;}return [T,L];}
function density(T,L){return T.reduce((n,[a,l,c])=>n+c*(L/l),0n);}

const bank=[[3,6,0],[5,20,1],[7,21,1],[13,156,2],[1093,364,3],[3511,1755,5],[11,110,3],[17,136,3],[31,155,2],[23,253,0],[19,342,2],[43,602,5],[73,657,8],[29,812,7],[41,820,9],[127,889,2],[89,979,1],[47,1081,1],[37,1332,32],[151,2265,14],[71,2485,20],[53,2756,7],[79,3081,8]].map(([p,m,r])=>[p,BigInt(m),BigInt(r)]);

function lcm(a,b){return a/gcd(a,b)*b;}
function overlaps(B,L,m,P){
 const g=gcd(L,m),a=Array(Number(g)).fill(0n);
 for(const [r,l,c] of B){
  const d=gcd(m,l),v=c*(P/(l/d*m)),step=Number(d);
  for(let j=Number(r%d);j<a.length;j+=step)a[j]+=v;
 }
 return a;
}
function two(bank,i,j){
 const [,m,r0]=bank[i],[,n,s0]=bank[j],[B,L]=coherence(bank.filter((_,k)=>k!==i&&k!==j));
 const ell=lcm(m,n),P=lcm(L,ell),g=gcd(m,n),d=gcd(m,lcm(L,n)),e=gcd(n,lcm(L,m));
 const M=overlaps(B,L,m,P),N=overlaps(B,L,n,P),J=overlaps(B,L,ell,P);
 const di=Number(d),ei=Number(e),gi=Number(g),G=J.length,gg=n/g;
 const invV=gg===1n?0n:inv(mod(m/g,gg),gg);
 const mn=P/m+P/n,both=P/ell;
 const gain=(r,s)=>{let v=mn-M[r%M.length]-N[s%N.length];if((r-s)%gi===0){
   const h=Number((BigInt(r)+m*mod(BigInt((s-r)/gi)*invV,gg))%BigInt(G));
   v+=J[h]-both;
 }return v;};
 let r=Number(r0%d),s=Number(s0%e),w=gain(r,s),delta=0n;
 const old=w;
 for(let a=0;a<di;a++)for(let b=0;b<ei;b++){
  const t=gain(a,b);if(t>w){w=t;r=a;s=b;}
 }
 return {r:BigInt(r),s:BigInt(s),delta:w-old,P,domain:di*ei};
}
function sweep(bank){
 let best=null,checks=0;
 for(let i=0;i<bank.length;i++)for(let j=i+1;j<bank.length;j++){
  const o=two(bank,i,j);checks+=o.domain;
  if(o.delta>0n&&(!best||o.delta*best.P>best.delta*o.P))best={...o,i,j};
 }
 return {best,checks};
}

function inventory(P){
 const sp=new Uint32Array(P+1),rows=[];
 const pow=(a,b,p)=>{let z=1;for(;b;b=Math.floor(b/2),a=a*a%p)if(b%2)z=z*a%p;return z;};
 const bigPow=(a,b,p)=>{let z=1n;for(;b;b>>=1n,a=a*a%p)if(b&1n)z=z*a%p;return z;};
 for(let p=3;p<=P;p+=2)if(!sp[p]){
  if(p*p<=P)for(let j=p*p;j<=P;j+=2*p)if(!sp[j])sp[j]=p;
  let a=p-1,t=a,y=2;
  while(a%2===0){a/=2;while(t%2===0&&pow(2,t/2,p)===1)t/=2;}
  while(a>1){const q=sp[a]||a;while(t%q===0&&pow(2,t/q,p)===1)t/=q;while(a%q===0)a/=q;}
  const z=BigInt(p); if(bigPow(2n,BigInt(t),z*z)===1n)continue;
  rows.push([p,z*BigInt(t)]);
 }
 return rows.sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:a[0]-b[0]);
}
function extra(bank,rows,N){
 let [T,L]=coherence(bank);
 const used=new Set(bank.map(a=>a[0]));
 const added=[];
 for(const [p,m] of rows){
  if(used.has(p))continue;
  const [r,D]=best(T,L,m);
  T=add(T,r,m);L=D;bank.push([p,m,r]);added.push([p,String(m),String(r)]);used.add(p);
  if(added.length>=N)break;
 }
 const Q=10n**15n;
 const S=rows.reduce((s,[p,m])=>used.has(p)?s:s+Q/m,0n);
 const n=density(T,L),num=2n*n*Q*Q+(L-n)*(2n*S*Q-S*S),den=2n*L*Q*Q;
 return {added,n,L,S,density:Number(n)/Number(L),lower:Number(num)/Number(den),terms:T.length,num,den};
}
const cert=sweep(bank);
if(cert.best!==null||cert.checks!==1383511)throw Error("pair audit");
const z=extra(bank,inventory(10**6),20);
if(z.n!==21898046015199966769968990088250495004903309801811037014163835438029799114900n||z.L!==70629750546137294811915078349729565260202203939200340461663160583466570668400n||z.S!==2467406729292n||z.terms!==309821)
 throw Error("certificate");
if(z.num*100000000n <= 31174028n*z.den)throw Error("strict bound");
console.log({audit:cert.checks,lower:z.lower});
```

## Transfers

* The [CRT shared-skeleton proof](https://github.com/eliottcassidy2000/math/commit/584a41d56349de33b2fee749915d01a4274003cd) projects each phase to shared coordinates. In a two-row move the shared quotient must include the other moving row, not just the frozen bank.
* The [two-shift signed-window moment](https://github.com/eliottcassidy2000/math/commit/e7273789b6a3768e396df1124dbb46f65455fcea) similarly keeps the real intersection after testing individual marginals; this union correction is deterministic CRT, not its random window law.
* The [short-lag Pell ambiguity](https://github.com/eliottcassidy2000/math/commit/9516fd56f4e56fecf0c82434809bb188735fb9f5) is a reason to separate the local optimization result from the global certificate. Even a large exact bank of local and two-row tests leaves changes on larger sets unresolved.
