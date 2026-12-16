# The first simultaneous early raw-square Collatz joins have horizon 32

For the positive shortcut map, write (B=8^k m), (m>0), (m\equiv1\pmod 8), (k\ge7), and (n=B-5). The first two landings are (y_1=3B/2-7), (y_2=9B/4-10). A marked join is a positive smaller rival with a different incoming edge and with its *raw* sum with the landing an integer square. The least possible maximum of the two rival lengths is **32**. This is not a general Collatz descent proof.

## A surviving pair, as a compact exact integer

Put (P=14755320499), (C=12460108455), (D=37380325345), (r=3486784401), (R=2944409909), and define positive integers (x,y) by
```
3x + y sqrt(6) = (6 + sqrt(6)) (5 + 2 sqrt(6))^1396758314638357
t = (2x^2-C)/P
B = R+r t
n = B-5
```
The huge exponent is an exact specification, not a search horizon. Modular squaring below checks (t\in\mathbb Z) and (B\equiv2^{21}\pmod{2^{24}}), so this is the (k=7) family. The displayed unit has norm one, hence (3x^2-2y^2=10); also (3C-D=20). Consequently
```
y1 + z1 = (P t+C)/2 = x^2
y2 + z2 = (3P t+D)/4 = y^2
```
The inverse words from the two actual landings to (z_1,z_2) respectively are
```
00100011011011011111111111001011
00001011111111101111111100001011
```
Read 0 as (u\mapsto2u) and 1 as (u\mapsto(2u-1)/3). The affine endpoints give exactly those sums and are integral; an intermediate denominator 3 cannot disappear later, so the full inverse paths are integral and the odd branches really are odd. Both rivals are positive and below (n). All affine path labels, including (n) and both landings, are distinct for (B\ge 2^{21}): the replay checks every possible collision root is below 281 or that the affine difference is a nonzero constant. Both words start with even inversion, so the incoming edges are fresh and the landings are the first meetings. All exponents in the above expression obtained by adding a positive multiple of a common modular return period to the displayed exponent give further witnesses.

## Excluding maximum length 31

Start with the [length-30 trie scan](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md). For reproducibility the replay here uses the all-odd inverse lower envelope (f^j(u)=(2/3)^j(u+1)-1), where (f(u)=(2u-1)/3); in that scan's variables the continuation intercept is `D*(b+d)-d*Q`. When the 2-adic valuation is too deep for the original fixed precision, retain that tape provisionally. Enumerate all compatible pairs, not just the cheapest tape at a trie node. The length-30 census is reproduced; at length 31 exactly three compatible pairs remain. Their lengths and rejecting common square moduli are ((31,21):41^2), ((31,28):43^2), and ((29,31):3^6). In each case iterate one *common* parameter over the whole residue ring; there is no parameter making both raw sums square. This covers all (k\ge7) since it imposes no dyadic restriction in the odd-prime tests.

The sparse small-norm survivor is a genuine instance of the [joint Pell test](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md). The same-congruence mark follows the [aliquot integral-lift archive](https://github.com/eliottcassidy2000/math/blob/0d0c1d2dbef46f48385bc0c46258ca547565e24b/05-knowledge/results/aliquot_mathieu_mod19_phase_and_integral_lift_20261209.md); the [quadratic cycles archive](https://github.com/eliottcassidy2000/math/blob/0d0c1d2dbef46f48385bc0c46258ca547565e24b/05-knowledge/results/minus7_5_minus1_cyclotomic_collatz_20261201/README.md) motivates seeking the smallest quadratic norm; and the [Giuga pending-guard compiler](https://github.com/eliottcassidy2000/math/blob/0d0c1d2dbef46f48385bc0c46258ca547565e24b/05-knowledge/results/adaptive_giuga_completion_20261014g.md) motivates deferring unknown deep local tests instead of rejecting the partial tape.

### Fast exact witness replay (Node.js)
```js
const P=14755320499n,C=12460108455n,D=37380325345n,R=2944409909n,r=3486784401n;
const E=1396758314638357n, M=P*2n**24n;
const assert=x=>{if(!x)throw Error("certificate")};
const times=(u,v)=>[(u[0]*v[0]+6n*u[1]*v[1])%M,(u[0]*v[1]+u[1]*v[0])%M];
let u=[6n,1n],v=[5n,2n];
for(let e=E;e;e>>=1n,v=times(v,v))if(e&1n)u=times(u,v);
assert(u[0]===3422708746442842n&&u[1]===234584747942738081n);
const x=u[0]*(M%3n===1n?(2n*M+1n)/3n:(M+1n)/3n)%M;
assert((2n*x*x-C)%P===0n);
const t=(2n*x*x-C)/P;
assert((R+r*t)%2n**24n===2n**21n);
assert(3n*C-D===20n);
const W=["00100011011011011111111111001011","00001011111111101111111100001011"];
let paths=W.map((w,i)=>{let [a,b,d]=i?[9n,-40n,4n]:[3n,-14n,2n],path=[[a,b,d]];assert(w.length===32&&w[0]==="0");for(const s of w){[a,b,d]=s==="0"?[2n*a,2n*b,d]:[2n*a,2n*b-d,3n*d];path.push([a,b,d]);}return path;});
for(let i=0;i<2;i++){let [a,b,d]=paths[i].at(-1),[g,j,q]=paths[i][0],h=d/q;assert((a+g*h)*r===(i?3n:1n)*P*h);assert((a+g*h)*R+b+j*h===(i?D:C)*h);assert(a<d&&(a-d)*2n**21n+b+5n*d<0n);}
const Z=[[1n,-5n,1n],...paths.flat()];for(let i=0;i<Z.length;i++){let [a,b,d]=Z[i];assert(a>0n&&a*2n**21n+b>0n);for(let j=0;j<i;j++){const [g,h,q]=Z[j],A=a*q-g*d,B=b*q-h*d;assert(A?(-B/A<281n):B!==0n);}}
```
### Exhaustive lower-bound replay (Node.js)
```js
const PR=[]; {const S=new Uint8Array(10000000);for(let i=2;i<S.length;i++){if(S[i])continue;PR.push(i);if(i*i<S.length)for(let j=i*i;j<S.length;j+=i)S[j]=1;}}
function scan(z,p,q,L){const B0=2n**21n, good=[];const P=Array.from({length:L+3},(_,i)=>3n**BigInt(i));const pow=Array.from({length:L+3},(_,i)=>2n**BigInt(i));const inv=(a,m)=>{let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return (c%m+m)%m};let max=l=>L-l;const I=P.map(m=>{let r=1n,inv2=(m+1n)/2n;return pow.map(()=>{let s=r;r=r*inv2%m;return s;});});
function dfs(a,b,d,h,w){
 let l=w.length,g=P[Math.min(h,z===7?1:2)];if(b%g)return;
 if(a<d){if(!guard({l,h,b,d,z},z===7?1:2)){if(a*B0+b>=(B0-5n)*d)throw Error('contractor not yet below at lower endpoint');let r=P[Math.max(0,h-(z===7?1:2))],R=r===1n?0n:((-b/g*I[Math.max(0,h-(z===7?1:2))][l])%r+r)%r;good.push({l,w,R,r,h,a,b,d,z});}}
 else{if(a*B0+b<(B0-5n)*d)throw Error("exceptional slope "+w);if(max(l)>0){let D=pow[max(l)], Q=P[max(l)], pa=a*D,pb=D*(b+d)-d*Q,pd=d*Q;if(pa>=pd&&pa*B0+pb>=(B0-5n)*pd)return;}}
 if(l===L)return;
 dfs(2n*a,2n*b,d,h,w+"0");dfs(2n*a,2n*b-d,3n*d,h+1,w+"1");
}
dfs(2n*p,-2n*BigInt(z)*q,q,0,"0");return good;}

const mod=(x,p)=>(x%p+p)%p;
function pw(x,n,p){let r=1n;for(;n;n>>=1n,x=x*x%p)if(n%2n)r=r*x%p;return r}
const cache=new Map;
function factors(n){
 if(cache.has(n))return cache.get(n);
 let m=Number(n),out=[];if(!Number.isSafeInteger(m))throw Error("precision factors");for(let p of PR){if(p*p>m)break;if(m%p===0){let e=0;while(m%p===0){m/=p;e++}out.push([BigInt(p),e]);}}if(PR.at(-1)**2<m)throw Error("prime bound");m=BigInt(m);
 if(m>1n)out.push([m,1]);cache.set(n,out);return out;
}
function guard(w,j){
 const q=2n**BigInt(j),D=w.d/q,C=(w.b-BigInt(w.z)*w.d)/q;
 if(!C)throw Error("zero shadow needs its own precision");
 let c=C,v=0;while(c%2n===0n){c/=2n;v++}
 if(v<17&&(v%2||mod(c*D,8n)!==1n))return 2n;
 for(const [p,e] of factors(2n**BigInt(w.l)+3n**BigInt(w.h))){
  let v=0,c=C;while(v<e&&c%p===0n){v++;c/=p;}
  if(v!==e&&(v%2||pw(mod(c*D,p),(p-1n)/2n,p)!==1n))return p;
 }
 return 0n;
}

function joint(a,b) {
 const r=a.r>b.r?a.r:b.r, R=a.r>b.r?a.R:b.R;
 const F=[a,b].map((w,i)=>{const q=2n**BigInt(i+1),D=w.d/q,H=w.a+3n**BigInt(i+1)*D,C=w.b-BigInt(w.z)*w.d;const aa=H*r,cc=H*R+C;if(aa%D||cc%D)throw Error("joint residue");return [aa/D,cc/D,q];});
 for(let M of [729,625,343,121,169,289,361,529,841,961,1369,1681,1849,2209,2809,3481,3721,4489,5041,5329,6241,6889,7921,9409]){
  const Q=new Uint8Array(M);for(let i=0;i<M;i++)Q[i*i%M]=1;
  const Z=F.map(([aa,cc,q])=>[aa,cc].map(x=>Number(mod(x*inv(q,BigInt(M)),BigInt(M)))));
  let ok=false;for(let t=0;t<M;t++)if(Z.every(([g,h])=>Q[(g*t+h)%M])){ok=true;break;}if(!ok)return M;
 }
 return 0;
}
function inv(a,m){let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return (c%m+m)%m}

const L=31;
let X=scan(7,3n,2n,L),Y=scan(10,9n,4n,L);let pref=new Map,root=new Map,pairs=[];function get(M,k){if(!M.has(k))M.set(k,[]);return M.get(k);}
for(let a of X){get(root,a.r+":"+a.R).push(a);for(let p=a.r;p>=1n;p/=3n)get(pref,p+":"+(a.R%p)).push(a);}
for(let y of Y){for(let a of pref.get(y.r+":"+y.R)||[])pairs.push([a,y]);for(let p=y.r/3n;p>=1n;p/=3n)for(let a of root.get(p+":"+(y.R%p))||[])pairs.push([a,y]);}

const found=pairs.map(([a,b])=>[a.l,b.l,joint(a,b)]).sort().join(";");
if(found!=="29,31,729;31,21,1681;31,28,1849")throw Error(found);
console.log(found);
```
