# Sharp paired-square join horizon: 31 excluded, 32 attained

For the positive shortcut, start at n=B−5 with B=8^k m, k≥7 and m≡1 mod 8. The actual first two landings are y₁=3B/2−7 and y₂=9B/4−10. At each require a positive rival below n, a fresh incoming edge, and that the sum of the rival and its actual landing be an integer square. The minimum of the larger of the two shortcut lengths is **32**. This is a statement about two marked joins, not a first-descent certificate.

## 31: common legality leaves exactly three pairs, all impossible

I extended the [length-30 prefix join](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md) by one layer. The replay has 3,638 individually eligible second tapes. Only two individually eligible first tapes have compatible ternary cylinders with those second tapes, yielding three pairs. The replay also verifies the affine height branches at B=2^21, hence they hold at every larger admissible B. A backward odd move f(v)=(2v−1)/3 is the smaller inverse; f iterated all the way to the horizon bounds every shorter positive route below, so branches with its minimum still above the start are disposable.

* (31,21): the common ray has reduced slope pair (a,b)=(11268536098,15046824627), so the square roots would satisfy b x²−a y²=−25632878806. The right-hand side has 41-adic valuation one, but a/b is a nonsquare mod 41. Reducing first mod 41 forces both roots divisible by 41, a contradiction mod 41².
* (31,28): (a,b)=(11268536098,11265659571), with right-hand side −14177660118. The identical argument at 43 gives a contradiction mod 43².
* (29,31): the first raw sum on the shared ternary class is 2 mod 3.

This applies at every k≥7, including the nonunit lane. Using a common progression in B here is essential: the three pairs are not excluded by looking at each sum in isolation.

## 32: a common seed with two actual squares

Fix k=7. Take B=B₀+Mt, where B₀=28633905319903232 and M=58498535041007616. Inverse tapes, with 0=double and 1=apply (2v−1)/3, read from landing to rival:

    00100011011011011111111111001011
    00001011111111101111111100001011

On this ray the two raw sums are C+At and (3(C+At)−10)/2, where C=60586259651158916 and A=123776599580475392. This is the joint Pell test, independently proposed in [the marked-conic note](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md), in a case with small reduced coefficients 3 and 2. The shared seed has not been eliminated from the witness.

Define (x,y) by applying the integer matrix [[5,4],[6,5]] exactly **1396758314638357** times to (2,1). It preserves 3x²−2y²=10. Modular powering gives x≡42399769442306078 mod A and x²≡C mod A. Thus t=(x²−C)/A is a nonnegative integer, and the two sums are the actual squares x² and y² at this same B. Positivity follows already from x increasing by a factor of at least 5 per step. The certificate is written by recurrence so verifying it does not require expanding the enormous seed in decimal. Taking exponents in the same phase modulo the order of the matrix mod A gives infinitely many witnesses.

Affine replay checks all 64 inverse moves, the dyadic start, positive smaller rivals, and first meetings with the reference prefixes. It also checks that the two rival paths have no mutual vertex before their named joins. Inverse integrality guarantees parity: double gives an even predecessor, while an integral (2v−1)/3 is odd. The distinctness check compares both the intercept at B₀ and the slope, so it applies to the actual giant seed rather than a sample point.

## Standalone witness replay

```js
const E=1396758314638357n;
const B0=28633905319903232n, M=58498535041007616n;
const A=123776599580475392n, C=60586259651158916n;
const p=14755320499n;
const T=[5n,4n,6n,5n];
const mod=(x,m)=>(x%m+m)%m;
function check(ok,msg){if(!ok)throw Error(msg);}
function mul([a,b,c,d],[e,f,g,h],n){
 return [a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(x=>mod(x,n));
}
let U=[1n,0n,0n,1n],V=T;
for(let e=E;e;e>>=1n,V=mul(V,V,A))if(e&1n)U=mul(U,V,A);
let x=mod(2n*U[0]+U[1],A),y=mod(2n*U[2]+U[3],A);
check(mod(x*x-C,A)===0n,"Pell seed residue");
check(mod(3n*x*x-2n*y*y-10n,A)===0n,"Pell norm");
check(A===p*2n**23n && B0%2n**24n===2n**21n && M%2n**24n===0n,"dyadic seed");

const tapes=[594411467,201260811].map(x=>x.toString(2).padStart(32,"0"));
const ref=[[1n,-5n,1n],[3n,-14n,2n],[9n,-40n,4n]];
function inverseTape([a,b,d],w){
 const path=[[a,b,d]];
 for(let e of w){[a,b,d]=e==="0"?[2n*a,2n*b,d]:[2n*a,2n*b-d,3n*d];path.push([a,b,d]);}
 return path;
}
const val=([a,b,d],B)=>(a*B+b)/d;
const paths=tapes.map((w,i)=>inverseTape(ref[i+1],w));
for(let i=0;i<2;i++){
 check(tapes[i][0]==="0","fresh edge");
 for(let [a,b,d] of paths[i])check((a*B0+b)%d===0n && a*M%d===0n && a*B0+b>0n,"positive integral path");
 const z=paths[i].at(-1),[a,b,d]=z;
 check(a<d && val(z,B0)<B0-5n,"strict smaller rival");
 const l=ref[i+1],v=val(l,B0)+val(z,B0),inc=val(l,B0+M)+val(z,B0+M)-v;
 if(i===0)check(v===C&&inc===A,"first raw sum");
 else check(2n*v===3n*C-10n&&2n*inc===3n*A,"second raw sum");
}
function distinct([a,b,d],[u,v,w]){
 const slope=a*w-u*d, offset=b*w-v*d;
 return slope===0n ? offset!==0n : (slope*B0+offset)*slope>0n;
}
for(let i=0;i<2;i++)for(let r of paths[i].slice(1))for(let s of ref.slice(0,i+2))check(distinct(r,s),"first meeting");
for(let r of paths[0].slice(1))for(let s of paths[1].slice(1))check(distinct(r,s),"distinct rival paths before joins");
console.log({tapes,x:String(x),y:String(y)});
```

## Length-31 exhaustive replay

The enumeration and individual square guard below are adapted from the linked length-30 note. The slope test and pruning use exact integers. Once a complete second-bank trie has been built, an incompatible first-tape prefix can be dropped: subsequent odd divisions only refine its ternary class. The valuation check at all odd prime powers is applied to a single tape before any pair is scored.

```js
const mod=(x,p)=>(x%p+p)%p;
function pw(x,n,p){let r=1n;for(;n;n>>=1n,x=x*x%p)if(n%2n)r=r*x%p;return r}
const cache=new Map;
function factors(n){
 if(cache.has(n))return cache.get(n);
 let m=n,out=[];
 for(let p=3n;p*p<=m;p+=2n)if(m%p===0n){let e=0;while(m%p===0n){m/=p;e++}out.push([p,e]);}
 if(m>1n)out.push([m,1]);cache.set(n,out);return out;
}
function guard(w,j){
 const q=2n**BigInt(j),D=w.d/q,C=(w.b-BigInt(w.z)*w.d)/q;
 if(!C)throw Error("zero shadow needs its own precision");
 let c=C,v=0;while(c%2n===0n){c/=2n;v++}if(v>=17)throw Error("precision");
 if(v%2||mod(c*D,8n)!==1n)return 2n;
 for(const [p,e] of factors(2n**BigInt(w.l)+3n**BigInt(w.h))){
  let v=0,c=C;while(v<e&&c%p===0n){v++;c/=p;}
  if(v!==e&&(v%2||pw(mod(c*D,p),(p-1n)/2n,p)!==1n))return p;
 }
 return 0n;
}

function scanFast(j,L,ok=()=>true){
 const z=j===1?7n:10n,q=2n**BigInt(j),p=3n**BigInt(j), B0=2n**21n, out=[];
 const P=Array.from({length:L+2},(_,i)=>3n**BigInt(i)), T=P.map((_,i)=>2n**BigInt(i)), inv=P.map(d=>T.map((_,l)=>d===1n?0n:pw((d+1n)/2n,BigInt(l),d)));
 function visit(l,h,b,w,R,r,odd){
  const a=T[l]*p,d=q*P[h],g=P[Math.min(h,j)];
  if(odd){if(b%g)return;r=P[Math.max(h-j,0)];R=r===1n?0n:mod((-b/g)*inv[h-j][l],r);if(!ok(R,r))return;}
  if(a<d){if(a*B0+b>=(B0-5n)*d)throw Error('height lower');let v={l,w,R,r,h,a,b,d,z:Number(z)};if(!guard(v,j))out.push(v);}
  else { if(a*B0+b<(B0-5n)*d)throw Error('height upper'); if(l<L){const D=T[L-l],Q=P[L-l],pa=a*D,pb=D*(b-d)+d*Q,pd=d*Q;if(pa>=pd&&pa*B0+pb>=(B0-5n)*pd)return;}}
  if(l===L)return;
  visit(l+1,h,2n*b,w*2,R,r,false);visit(l+1,h+1,2n*b-d,w*2+1,R,r,true);
 }
 visit(1,0,-2n*z*q,0,0n,1n,true);
 return out;
}
function extend(L,M){
 const Y=scanFast(2,M), exact=new Map(), anc=new Set();
 for(let y of Y){let k=y.r+":"+y.R;if(!exact.has(k))exact.set(k,[]);exact.get(k).push(y);for(let r=y.r;r>0n;r/=3n)anc.add(r+":"+(y.R%r));}
 function ok(R,r){if(anc.has(r+":"+R))return true;for(r/=3n;r>0n;r/=3n)if(exact.has(r+":"+(R%r)))return true;return false;}
 const X=scanFast(1,L,ok),s=new Map(), desc=new Map();
 for(let x of X){let k=x.r+":"+x.R;if(!s.has(k))s.set(k,[]);s.get(k).push(x);for(let r=x.r;r>0n;r/=3n){let k=r+":"+(x.R%r);if(!desc.has(k))desc.set(k,[]);desc.get(k).push(x);}}
 const pairs=[];for(let y of Y){for(let x of desc.get(y.r+":"+y.R)??[])pairs.push([x,y]);for(let r=y.r/3n;r>0n;r/=3n)for(let x of s.get(r+":"+(y.R%r))??[])pairs.push([x,y]);}
 return {counts:[X.length,Y.length,pairs.length],pairs};
}
function assess(x,y){
 let R=x.r>y.r?x.R:y.R,M=x.r>y.r?x.r:y.r;while(R%4n)R+=M;M*=4n;
 const form=(w,j)=>{let p=3n**BigInt(j),A=(2n**BigInt(w.l)+3n**BigInt(w.h))*p,C=w.b-BigInt(w.z)*w.d;
 if(A*M%w.d||(A*R+C)%w.d)throw Error("nonintegral");
 return [A*M/w.d,(A*R+C)/w.d];};
 let [a,c]=form(x,1),[b,d]=form(y,2);
 for(let m of [3,9,27,81,243,729]){let squares=new Uint8Array(m);for(let i=0;i<m;i++)squares[i*i%m]=1;let mm=BigInt(m),am=Number(mod(a,mm)),bm=Number(mod(b,mm)),cm=Number(mod(c,mm)),dm=Number(mod(d,mm));let ok=false;for(let i=0;i<m;i++)if(squares[(am*i+cm)%m]&&squares[(bm*i+dm)%m]){ok=true;break;}if(!ok)return {m};}
 function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
 let g=gcd(a,b);a/=g;b/=g;let D=b*c-a*d,N=D<0n?-D:D;
 if(N>0n){while(N%2n===0n)N/=2n;for(let [p,e] of factors(N))if((e%2)&&a%p&&b%p&&pw(mod(a*b,p),(p-1n)/2n,p)===p-1n)return {p,e,a,b,D};}
 return {a,b,c,d,D,R,M};
}

const res=extend(31,31);
check(String(res.counts)==="2,3638,3","length-31 compatible pairs");
const rejects=res.pairs.map(([x,y])=>{const t=assess(x,y);return [x.l,y.l,String(t.p??t.m)];});
check(JSON.stringify(rejects)===JSON.stringify([[31,21,"41"],[31,28,"43"],[29,31,"3"]]),"length-31 exclusions");
console.log(rejects);
```
