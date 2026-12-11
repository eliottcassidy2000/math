# Erdős #885: mixed curvature and exact anchor decks

[Conjectures.io's target](https://conjectures.io/problems/erdos885-erdos-885) is open in general. [Bremner's published result](https://doi.org/10.1142/S1793042119500581) is the four-by-four milestone (see also the [pinned formal statement and its historical attributions](https://github.com/google-deepmind/formal-conjectures/blob/7d1a8c9912747679d0093f6d1216420c33ee5ffa/FormalConjectures/ErdosProblems/885.lean)). This note gives necessary localization bounds at all orders and an exact finite deletion deck for one known four-by-four grid. It gives neither an unrestricted nonexistence result nor a five-by-five witness.

## All-order two-axis localization

Let increasing positive row integers \(N_i\) share increasing nonnegative factor differences \(d_j\). Write \(A_i=4N_i,\ B_j=d_j^2,\ X_{ij}=\sqrt{A_i+B_j}\). Then \(X_{ij}\) is a positive integer congruent to \(d_j\bmod 2\). Conversely these square conditions give factors \((X_{ij}\pm d_j)/2\). The square-root presentation is the two-axis version of the one-row gap argument in [Erdős and Rosenfeld, §4](https://matwbn.icm.edu.pl/ksiazki/aa/aa79/aa7944.pdf).

Choose any \(r+1\) rows and \(s+1\) columns, \(r,s\ge1\), and set \(k=r+s\). For a list \(A\) let
\[
D_i(A)=\prod_{h\ne i}(A_i-A_h),\quad
L_A=\mathrm{lcm}_i |D_i(A)|,\quad u_i=L_A/D_i(A);
\]
make \(L_B,v_j\) the same way. Put \(C=\sum_{ij}u_iv_j X_{ij}\), \(Z_-=\min A+\min B\), and \(Z_+=\max A+\max B\). Then \(C\) has sign \((-1)^{k-1}\). It is a nonzero multiple of 2, and a multiple of 4 when all the selected differences are even. More precisely, with \(c_k=\left|\prod_{h=0}^{k-1}(1/2-h)\right|\),
\[
\frac{L_A L_B c_k}{r!s!\,Z_+^{\,k-1/2}}
< |C| <
\frac{L_A L_B c_k}{r!s!\,Z_-^{\,k-1/2}}.
\]
Thus the open interval must contain a positive multiple of the specified modulus. Use the actual LCMs: large common factors in barycentric denominators make structured charts especially cheap to reject. For \(r=s=1\) the upper bound implies \((N_2-N_1)(d_2^2-d_1^2)>g(4N_1+d_1^2)^{3/2}\) with \(g=2\), or \(g=4\) in the even-even chart. Example: rows \(10^6,1.1\cdot10^6\) and columns \(0,100\) are excluded by the mixed screen; neither individual one-row root-gap bound excludes the two columns.

**Proof.** \(C/(L_A L_B)\) is the iterated divided difference of \(\sqrt{a+b}\), first of order \(s\) in \(b\), then \(r\) in \(a\). Apply the divided-difference mean-value theorem to the resulting smooth function of \(a\), differentiate the finite linear combination \(r\) times, then apply the theorem in \(b\). The quotient is \(f^{(k)}(\xi+\eta)/(r!s!)\), at strictly interior \(\xi,\eta\) in their respective intervals, for \(f(z)=\sqrt z\). This proves sign and both analytic bounds. Modulo 2, \(X_{ij}\) depends only on the column and \(\sum u_i=0\). For all-even columns \(X_{ij}/2\equiv N_i+(d_j/2)^2\bmod 2\), since an integer and its square have the same parity. Both weight sums vanish, so \(C/2\) is even. The factors 2 and 4 cannot be enlarged uniformly even for rectangles: rows \(8,120\) with columns \(2,7\) give \(C=-2\), and \(15,120\) with \(2,14\) give \(C=-4\).

## An exact deletion deck of a known grid

Take the September 23, 2026 example reported in the [problem discussion](https://www.erdosproblems.com/forum/thread/885): rows \(515504,3542528,6010004,19523504\), columns \(872,4328,5003,11672\).

* All four columns admit exactly these four rows. Omit the columns in the displayed order: the additional rows are respectively \(\{97731504,143523380\}\), empty, \(\{2181504,85187504\}\), empty.
* Every triple of these four rows already forces exactly the displayed four columns. In particular no five-by-five solution can retain any three rows from this example, even if allowed to replace all its columns.

These are global finite searches for the specified anchors, not truncations. For column anchors \(d<e\), enumerate \(u v=e^2-d^2\) with \(0<u<v\), \(u\equiv v\bmod2\), and test \(N=(((v-u)/2)^2-d^2)/4\). This is the familiar two-difference factorization. For row anchors \(N<M\), the two roots have the same parity, so their half-difference and half-sum give \(0<u<v\), \(uv=M-N\). Test \(d^2=(v-u)^2-4N\); the other root is \(v+u\). For either deck filter the remaining anchors by exact squares. The row and column constructions exhaust all possibilities, including \(d=0\).

The next search should replace at least two rows before trying to extend this seed. More generally, factor the smallest convenient nonzero anchor product, cache complete triplet decks, and apply the mixed inequalities to local rectangles before attempting a dense join. This is a finite-chart heuristic, not a guarantee about unrestricted seed height.

## Archive draws

* [Fermat near-square slot certificate](https://github.com/eliottcassidy2000/math/commit/cda2229508eb2b284f35b3cd81bba7fbe9afef4b): square tests turn a close-factor window into a rigorous exclusion, not primality. Here the localization uses *two* axes and does not depend on the Fermat form.
* [Pollock CRT collision pruning](https://github.com/eliottcassidy2000/math/commit/aed7f65e18f6a39c73461ab89ad3669f7f252641): prune with sparse exact anchors before testing a complete collision. Here factoring anchors gives exact row/column decks, not a residue-only test.
* [Fibonacci boxes and the three K4 matchings](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac): taking crossing rather than adjacent pairings exposes a different invariant. Here the alternating four-corner trace detects curvature invisible from one row. It is not a Jacobian extension criterion.

## Exact replay (JavaScript)

The seed deck, both sharp modulus examples, and 19,251 mixed certificates are replayed. All checks use BigInt arithmetic, including the analytic comparison after squaring; the approximate initial square root is corrected before use.

```js

const Ns=[515504n,3542528n,6010004n,19523504n], Ds=[872n,4328n,5003n,11672n];
const sq=x=>{if(x<0n)return -1n;let a=BigInt(Math.floor(Math.sqrt(Number(x))));while((a+1n)**2n<=x)a++;while(a*a>x)a--;return a*a===x?a:-1n;};
const ok=(n,d)=>sq(4n*n+d*d)>=0n;
const divs=x=>{const out=[];for(let a=1n;a*a<x;a++)if(x%a===0n)out.push([a,x/a]);return out;};
const completeRows=ds=>{const [d,e]=ds, out=[];
 for(const [u,v] of divs(e*e-d*d)){if((v-u)%2n)continue;const t=(v-u)/2n,b=t*t-d*d;if(b>0n&&b%4n===0n&&ds.every(z=>ok(b/4n,z)))out.push(b/4n);}return out.sort((a,b)=>a<b?-1:1);};
const completeCols=ns=>{const [n,m]=ns,out=[];
 for(const [u,v] of divs(m-n)){const s=(v-u)**2n-4n*n,d=sq(s);if(d>=0n&&ns.every(z=>ok(z,d)))out.push(d);}return out.sort((a,b)=>a<b?-1:1);};
const rowTables=[...Ds.map((_,i)=>completeRows(Ds.filter((_,j)=>i!==j))),completeRows(Ds)];
const colTables=[...Ns.map((_,i)=>completeCols(Ns.filter((_,j)=>i!==j))),completeCols(Ns)];

const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const lcm=(a,b)=>(a/gcd(a,b))*(b<0n?-b:b);
const weights=X=>{const d=X.map(x=>X.reduce((u,y)=>u*(x===y?1n:x-y),1n));
 const L=d.reduce(lcm,1n);return [L,d.map(t=>L/t)];};
const subs=(A,m)=>m===0?[[]]:A.flatMap((x,i)=>subs(A.slice(i+1),m-1).map(Y=>[x,...Y]));
let mixed=0, byParity={};
function check(ns,ds){
 const A=ns.map(n=>4n*n), B=ds.map(d=>d*d), [L,w]=weights(A),[M,z]=weights(B);
 const T=A.reduce((v,a,i)=>v+B.reduce((u,b,j)=>u+w[i]*z[j]*sq(a+b),0n),0n);
 const r=ns.length-1,s=ds.length-1,k=r+s, abs=T<0n?-T:T;
 const g=ds.every(d=>d%2n===0n)?4n:2n;
 if(T===0n || (T>0n)!==(k%2===1) || T%g)throw Error("sign or congruence");
 let num=1n,den=2n**BigInt(k);
 for(let i=0;i<k;i++){const a=BigInt(1-2*i);num*=a<0n?-a:a;}
 for(let i=2;i<=r;i++)den*=BigInt(i);
 for(let i=2;i<=s;i++)den*=BigInt(i);
 if((abs*den)**2n*(A[0]+B[0])**BigInt(2*k-1)>=(L*M*num)**2n)throw Error("upper cap");
 if((abs*den)**2n*(A.at(-1)+B.at(-1))**BigInt(2*k-1)<=(L*M*num)**2n)throw Error("lower cap");
 mixed++;
 if(r===1&&s===1&&abs===g&&!byParity[String(g)])byParity[String(g)]=[ns,ds];
}
for(const [ns,ds] of [[Ns,Ds],[[6925500n,37901500n,108448956n],[420n,3780n,14940n,76860n]]])
 for(let r=2;r<=ns.length;r++)for(let s=2;s<=ds.length;s++)for(const a of subs(ns,r))for(const b of subs(ds,s))check(a,b);
const boards=new Map();
for(let a=1;a*a<=6000;a++)for(let b=a;a*b<=6000;b++){
 const n=a*b;if(!boards.has(n))boards.set(n,[]);boards.get(n).push(b-a);}
const byPair=new Map();
for(const [n,ds] of [...boards].sort((a,b)=>a[0]-b[0]))
 for(const [d,e] of subs(ds.sort((a,b)=>a-b),2)){
   const key=d+":"+e;if(!byPair.has(key))byPair.set(key,[]);
   byPair.get(key).push(n);}
for(const [key,ns] of byPair){const ds=key.split(":").map(BigInt);
 for(const a of subs(ns,2))check(a.map(BigInt),ds);
 for(const a of subs(ns,3))check(a.map(BigInt),ds);}

const stringify=x=>JSON.stringify(x,(_,z)=>typeof z==="bigint"?String(z):z);
const rowExtra=rowTables.map(R=>R.filter(n=>!Ns.includes(n)));
if(stringify(rowExtra)!==stringify([[97731504n,143523380n],[],[2181504n,85187504n],[],[]])
 || rowTables.some(R=>!Ns.every(n=>R.includes(n)))
 || colTables.some(D=>stringify(D)!==stringify(Ds))
 || mixed!==19251
 || stringify(byParity)!==stringify({2:[[8n,120n],[2n,7n]],4:[[15n,120n],[2n,14n]]}))
 throw Error("replay mismatch");
({mixed,rowExtra:rowExtra.flat().length,columnDecks:colTables.length});
```
