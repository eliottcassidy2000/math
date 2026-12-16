# The first shared raw-square Collatz join pair occurs at horizon 32

**Exact result.** In the early-landing model of [the length-30 exclusion](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md), no seed with k≥7 supplies both fresh smaller square-marked rivals at length at most 31. A single exact seed at k=7 supplies two length-32 rivals. Thus the least possible maximum of the two inverse lengths is 32. This does not assert first descent for the original seed.

## Explicit witness

Use the shortcut and write n=B−5; the landings are y₁=3B/2−7 and y₂=9B/4−10. Define the positive integer pair (x,y) by applying the integer matrix
```
[ 5  4 ]
[ 6  5 ]
```
exactly **1396758314638357** times to the column (2,1). An exact seed is
```
B = (6973568802 x² + 92064214136) / 14755320499 .
```
It is convenient to represent it by this power rather than write out its decimal digits. The modular matrix calculation gives B≡2²¹ (mod 2²⁴) and B≡2944409909 (mod 3²⁰); it also verifies division by the displayed odd denominator. Consequently k=7, m=B/2²¹≡1 (mod 8). The shorter ternary cylinder, at precision 3¹⁹, is 619886975. The following words, read backward from their respective landings, give the actual rivals z₁,z₂:
```
00100011011011011111111111001011
00001011111111101111111100001011
```
Here 0 means multiply by 2, and 1 means (2u−1)/3. The two expressions for the **raw** sums after running the inverse words are
```
y₁ + z₁ = (14755320499 B − 92064214136) / 6973568802 = x²
y₂ + z₂ = (14755320499 B − 115309443476) / 4649045868 = y².
```
Indeed the matrix preserves 3x²−2y²=10, and substituting the definition of B proves the second equality over the integers. All the inverse divisions are legal: endpoint integrality from the two ternary cylinders implies intermediate integrality, since once a factor 3 remains in the reduced denominator, a later numerator of the form 2a or 2a−d cannot cancel it. Each branch begins with an even predecessor, different from the original odd predecessor. The affine replay checks no repeated vertex in either rival branch and no earlier hit on its original prefix, and both rivals are positive and below n. These checks hold throughout B≥10¹⁰⁰, well below the displayed seed since x≥2·5^E.

## Why length 31 is impossible

The complete certified search retains 236,731 and 3,638 individually square-eligible words, counting a word if its square progression can pass for some k≥7. Their common ternary cylinders leave only these three pairs (listed by their respective lengths). Eliminate the common seed B using the integer raw square variables:
```
lengths      equation M x² − L y² = N                              veto p
31, 28       11265659571 x² − 11268536098 y² = −14177660118          43
31, 21       15046824627 x² − 11268536098 y² = −25632878806          41
29, 31       12607836851 x² − 10194794274 y² =  23154247204         773
```
At the listed p, M and L are units, ML is a nonsquare, and vₚ(N)=1. If a solution existed, reduction modulo p would force p|x and p|y, implying p²|N. Thus these vetoes hold regardless of k, not just for the dyadic class used by the witness. At 32 the numerators of the two raw slopes actually coincide, and the denominators are in ratio 3:2. That collapses the simultaneous feasibility problem to a small Pell equation. The conceptual bridge is [the marked Pell test](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md), which keeps the common seed in both square equations rather than drawing independent roots.

The compiler reuses the affine length-30 search and its height bounds, with an exact variable-k dyadic test. At a current rational affine value v, the smallest possible inverse envelope for t more steps is (2/3)^t(v+1)−1, obtained by using the odd affine branch throughout; it is a lower bound on any legal positive continuation. A noncontracting envelope already at or above B−5 at B=2²¹ therefore prunes the whole suffix, for every B≥2²¹. The code also checks that no retained slope-at-least-one word dips below at the floor. For a single tape with odd-step count h and depth L its raw numerator after clearing the fixed factor 2^j has the form 3^j(2^L+3^h)2^(3k−j)(1+8t)+C, over the odd unit 3^h. On that dyadic ray the square test uses the exact class modulo 2^(3k+3−j). Once 3k−j≥v₂(C)+3 the answer is stable; C=0 is a separate two-parity check. Odd prime powers dividing 2^L+3^h test against the same fixed offset, independently of k. A recursive order certificate validates all prime factors used in the portable replay; the fast probable-prime screen alone never establishes primality.

### Replays

Length-31 exclusion:
```js

function scan(z,p,q,L,callback){const B0=2n**21n, good=[];const P=Array.from({length:L+3},(_,i)=>3n**BigInt(i));const pow=Array.from({length:L+3},(_,i)=>2n**BigInt(i));const inv=(a,m)=>{let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return (c%m+m)%m};let max=l=>L-l;
function dfs(a,b,d,h,w){
 let l=w.length,g=P[Math.min(h,z===7?1:2)];if(b%g)return;
 if(a<d){if(a*B0+b>=(B0-5n)*d)throw Error('contractor not yet below at lower endpoint');if(guard({d,b,z,l,h},z===7?1:2)===0n){let r=P[Math.max(0,h-(z===7?1:2))],R=r===1n?0n:((-b/g*inv((a/g)%r,r))%r+r)%r;callback({l,w,R,r,h,a,b,d,z});}}
 else{if(a*B0+b<(B0-5n)*d)throw Error("exceptional slope "+w);if(max(l)>0){let D=pow[max(l)], Q=P[max(l)], pa=a*D,pb=D*(b-d)+d*Q,pd=d*Q;if(pa>=pd&&pa*B0+pb>=(B0-5n)*pd)return;}}
 if(l===L)return;
 dfs(2n*a,2n*b,d,h,w+"0");dfs(2n*a,2n*b-d,3n*d,h+1,w+"1");
}
dfs(2n*p,-2n*BigInt(z)*q,q,0,"0");return good;}

const mod=(x,p)=>(x%p+p)%p;
function pw(x,n,p){let r=1n;for(;n;n>>=1n,x=x*x%p)if(n%2n)r=r*x%p;return r}
const cache=new Map;
function gcd(a,b){for(;b;){[a,b]=[b,a%b];}return a<0n?-a:a;}
function prime(n){if(n<2n)return false;for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n])if(n%p===0n)return n===p;
let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++}
for(const a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){if(a%n===0n)continue;let x=pw(a%n,d,n);if(x===1n||x===n-1n)continue;let j=1;for(;j<s;j++){x=x*x%n;if(x===n-1n)break;}if(j===s)return false;}return true;}
function factors(n){if(cache.has(n))return cache.get(n);const M=new Map;
function split(m){if(m===1n)return;if(prime(m)){certifyPrime(m);M.set(m,(M.get(m)||0)+1);return;}for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n])if(m%p===0n){split(p);split(m/p);return;}
for(let c=1n;;c++){let x=2n,y=2n,g=1n;const f=x=>(x*x+c)%m;while(g===1n){x=f(x);y=f(f(y));g=gcd(x-y,m);}if(g!==m){split(g);split(m/g);return;}}}
split(n);let f=[...M];cache.set(n,f);return f;}

const proved=new Set([2n]);
function certifyPrime(p){if(proved.has(p))return;
 for(const [q] of factors(p-1n)){let certified=false;for(let a=2n;a<p;a++){if(pw(a,p-1n,p)===1n&&gcd(pw(a,(p-1n)/q,p)-1n,p)===1n){certified=true;break;}}
 if(!certified)throw Error("unproved prime "+p);}
 proved.add(p);}
function guard(w,j){
 const q=2n**BigInt(j),D=w.d/q,C=(w.b-BigInt(w.z)*w.d)/q;
 const t=2n**BigInt(w.l)+D, A=3n**BigInt(j)*t;
 function v2(a){if(!a)return Infinity;let v=0;for(;a%2n===0n;a/=2n)v++;return v;}
 let isDyadic=false;
 if(C===0n){for(let k=7;k<=8;k++){const E=3*k-j;if(E%2===0&&mod(A*D,8n)===1n)isDyadic=true;}}
 else{let v=v2(C);
 for(let k=7;;k++){const E=3*k-j,c=C+(A<<BigInt(E)),f=v2(c);if(f>=E+3||f%2===0&&mod((c>>BigInt(f))*D,1n<<BigInt(Math.min(3,E+3-f)))===1n)isDyadic=true;
 if(E>=v+3||isDyadic)break;}}
 if(!isDyadic)return 2n;
 for(const [p,e] of factors(2n**BigInt(w.l)+3n**BigInt(w.h))){
  let v=0,c=C;while(v<e&&c%p===0n){v++;c/=p;}
  if(v!==e&&(v%2||pw(mod(c*D,p),(p-1n)/2n,p)!==1n))return p;
 }
 return 0n;
}

function census(L) {
 let Y=[],Xn=0,Yn=[0,0,0],Xlane=[0,0,0],Yby={},Xby={},root=new Map(),ancestor=new Map();
 function set(map,k,x){if(!map.has(k))map.set(k,[]);map.get(k).push(x);}
 scan(10,9n,4n,L,y=>{Yn[Number(y.R%3n)]++;Yby[y.l]=(Yby[y.l]||0)+1;set(root,y.r+":"+y.R,y);for(let p=y.r;p>1n;p/=3n)set(ancestor,p+":"+y.R%p,y);});
 let hits=[];
 scan(7,3n,2n,L,x=>{Xn++;Xlane[Number(x.R%3n)]++;Xby[x.l]=(Xby[x.l]||0)+1;
 let add=y=>hits.push([x,y]);for(let y of ancestor.get(x.r+":"+x.R)||[])add(y);
 for(let p=x.r/3n;p>1n;p/=3n)for(let y of root.get(p+":"+x.R%p)||[])add(y);
 });return {hits,Xn,Xlane,Yn,Xby,Yby};}

function squareConic(x,y){
 function lin(w){let j=w.z===7?1:2, A=w.a+w.d*3n**BigInt(j)/2n**BigInt(j), C=w.b-BigInt(w.z)*w.d;return [A,C,w.d];}
 let [a,c,d]=lin(x),[b,e,f]=lin(y),M=b*d,L=a*f,N=b*c-a*e,g=gcd(gcd(L,M),N);return [M/g,L/g,N/g];}
function oddValuationVeto(M,L,N,p){certifyPrime(p);if(M%p===0n||L%p===0n||!N)return false;
 let v=0;while(N%p===0n){N/=p;v++;}
 return v%2===1&&pw(mod(M*L,p),(p-1n)/2n,p)===p-1n;}

const out=census(31);
if(String(out.Xlane)!=="177474,2599,56658"||String(out.Yn)!=="548,68,3022"||out.hits.length!==3)throw Error("census mismatch");
const expected=new Map([["31:28",43n],["31:21",41n],["29:31",773n]]);
for(const [x,y] of out.hits){const key=x.l+":"+y.l,p=expected.get(key);if(!p||!oddValuationVeto(...squareConic(x,y),p))throw Error("conic mismatch");expected.delete(key); }
if(expected.size)throw Error("missing row");
```

Positive witness (only modular powers and exact affine arithmetic; no huge decimal integers allocated):
```js

const W=["00100011011011011111111111001011","00001011111111101111111100001011"], E=1396758314638357n, A=14755320499n,C=-92064214136n,D=6973568802n;
function mod1(a,m){return (a%m+m)%m;}
function testUnit(n,m){let [a,b,c,d]=[1n,0n,5n,2n];for(;n;n>>=1n){if(n&1n)[a,b]=[(a*c+6n*b*d)%m,(a*d+b*c)%m];[c,d]=[(c*c+6n*d*d)%m,2n*c*d%m];}return [(2n*a+2n*b)%m,(a+6n*b)%m];}
const ray=1n<<24n, tern=3n**20n, Mod=A*ray*tern;
const [x,y]=testUnit(E,Mod);
if(mod1(D*x*x-C-A*(1n<<21n),A*ray)!==0n)throw Error("dyadic and odd base");
if(mod1(D*x*x-C-A*2944409909n,A*tern)!==0n)throw Error("ternary cylinder");
const big=10n**100n;
const form=[[3n,-14n,2n],[9n,-40n,4n]], seed=[1n,-5n,1n];
function num([a,c,d],B){return a*B+c;}
function difference([a,b,c],[d,e,f]){return [a*f-c*d,b*f-c*e];}
function noTie(a,b){let [s,t]=difference(a,b);return (s>0n&&s*big+t>0n)||(s<0n&&s*big+t<0n)||(s===0n&&t!==0n);}
const ends=W.map((w,j)=>{
 let f=form[j],path=[f];
 for(let ch of w){let [a,c,d]=f;f=ch==="0"?[2n*a,2n*c,d]:[2n*a,2n*c-d,3n*d];path.push(f);}
 if(w.length!==32||w[0]!=="0"||path.some(f=>num(f,big)<=0n)||path.slice(1).some(f=>!noTie(f,seed)||j===1&&!noTie(f,form[0])))throw Error("path not fresh or positive");
 if(path.some((f,i)=>path.slice(i+1).some(g=>!noTie(f,g))))throw Error("repeated label");
 let [s,t]=difference(seed,f);if(!(s>0n&&s*big+t>0n))throw Error("not below seed");
 let [a,c,d]=f,[b,e,f0]=form[j];
 return [a*f0+b*d,c*f0+e*d,d*f0];
});
if(!difference(ends[0],[A,C,D]).every(v=>v===0n)||!difference(ends[1],[A,-115309443476n,4649045868n]).every(v=>v===0n))throw Error("raw forms");
if(2n*D!==3n*4649045868n||2n*(C+115309443476n)!==10n*4649045868n)throw Error("conic identity");

```

### Archive connections

- [Out-degree-one near-joins](https://github.com/eliottcassidy2000/math/blob/f024ffb89ae48ca06f7e45d57c4ac9d9b650e00a): preserve the literal incoming port; endpoint equality is not freshness.
- [Chan–Pak smoothness and atom floor](https://github.com/eliottcassidy2000/math/blob/0b06a8f82101c299eccaa583dba22c87434b516f): an obstruction at one prime can decisively veto an otherwise surviving projected candidate; no implication between the conjectures.
- [Odd-cycle cover packing and delayed choices](https://github.com/eliottcassidy2000/math/blob/557a67f0990478206285b8acd1bd39b274ee1807): two individually admissible views need not glue. Here the intermediate object is a conic with named congruences, not a join of marginal feasibility bits.
