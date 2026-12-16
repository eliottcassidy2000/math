# The equal-ratio 3617 minimum cannot have one to four excess hits

The [equal-ratio width-eight 451-arm minimum](https://github.com/eliottcassidy2000/math/blob/1016206065fbb6a3594bc91590e5e0876d7e1612/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md) has just one disjoint cover. There is no overlapping cover with **one, two, three or four excess incidences after restoring the dropped prefix tile**. Any different minimum in this ratio must have at least five and at most eight. This is separate from [excluding two invading cosets](https://github.com/eliottcassidy2000/math/blob/22c0b02f2183437ed5c11e066998998933a7f926/research/gilbreath-3617-overlapping-minimum-needs-three-invading-cosets.md).

Restoring step −6 gives 452 steps, each hitting one point in each eighth-power color. All points except the eight extra prefix residues −60,−58,−57,−55,−54,−52,−51,−49 must now be covered. A set H of missed points is therefore a subset of those eight. The multiset Y of excess hits has the same cardinality and same color counts as H. H and the support of Y are disjoint. These assertions use exact incidence counts, and in particular allow triple hits.

For a homomorphism from the multiplicative wheel into an auxiliary field, with character sum zero on the basic tile, the sums on H and Y must agree. In log coordinates the five auxiliary characters used are (field size, underlying root, exponent)=(227,2,85), (227,2,129), (227,2,209), (2939,2314,76), (197299,48226,117). Their values depend only on log mod 226. First search those quotient slots by matching sums of two shorter tuples, and then lift each slot in the prescribed color to its four possible residues. Filter by the additional power sum of exponent 2595 in the prime field itself. For H of sizes 1,2,3,4 the ordered excess-tuple survivor counts are 0,0,2,7.

Finally solve the log convolution equation for each survivor over F₂, reducing modulo X^3616−1. Extended Euclid supplies a particular solution and the common divisor has degree seven, so there are only 128 binary masks for each attainable target. The smallest weight among all these masks is **1734**, whereas any minimum with the restored tile would have weight 452. Thus none of the surviving defect pairs is realizable. This use of XOR tests the existence of a sufficiently sparse step mask, not just whether a target lies in the image.

Exact JavaScript replay, independent of a numerical solver. The mixed-radix key encodes five auxiliary residues and is below 2^53. The tally retains ordering within equal-color slots; ordered duplicates are harmless.
```js
const audit=(()=>{
const p=3617,N=3616,E=[0,18,1,36,2085,19,2055,54];
const P=[1],L=[];for(let i=1;i<N;i++)P[i]=P[i-1]*3%p;P.forEach((x,i)=>L[x]=i);
function mod(x,m){return (x%m+m)%m;}
function pow(x,n,p){let y=1;while(n){if(n%2)y=y*x%p;n=Math.floor(n/2);x=x*x%p;}return y;}
const char=[[227,2,85],[227,2,129],[227,2,209],[2939,2314,76],[197299,48226,117]];
for(let [q,b,e] of char)if(pow(b,N,q)!==1||E.reduce((z,l)=>z+pow(b,e*l,q),0)%q)throw Error("bad character");
const M=char.map(x=>x[0]),Sig=Array.from({length:226},(_,t)=>char.map(([q,b,e])=>pow(b,e*t,q)));
const P0=[-60,-58,-57,-55,-54,-52,-51,-49,-48,-42,-36,-30,-24,-18,-12,-6].map(x=>p+x);
const F=P0.filter(x=>!Array.from({length:8},(_,i)=>(p-6)*(i+1)%p).includes(x));
const B=Array.from({length:8},(_,c)=>Array.from({length:113},(_,a)=>c+8*a).map(e=>mod(e,226)));
function key(a,t,neg=false){let k=0;for(let i=0;i<M.length;i++)k=k*M[i]+(neg?mod(t[i]-a[i],M[i]):a[i]);return k;}
const zeros=M.map(()=>0),cache=new Map;
function choices(cs,fn){
 const xs=[];
 function loop(i,C){if(i===cs.length){fn(C,xs);return;}for(const x of B[cs[i]]){xs.push(x);loop(i+1,C.map((v,j)=>(v+Sig[x][j])%M[j]));xs.pop();}}
 loop(0,zeros);
}
function table(cs){let k=cs.join("");if(cache.has(k))return cache.get(k);let T=new Map;choices(cs,(v,x)=>{let a=key(v),z=T.get(a);if(!z)T.set(a,[x.slice()]);else z.push(x.slice());});cache.set(k,T);return T;}
const out=Array.from({length:9},()=>[0,0,0]),wins=[];
function test(cap){for(let s=1;s<256;s++){
 const h=F.filter((_,i)=>s>>i&1).map(x=>L[x]);const n=h.length;if(n>cap)continue;out[n][0]++;
 const cs=h.map(a=>a%8).sort((a,b)=>a-b),sigs=M.map((q,j)=>h.reduce((v,l)=>v+Sig[l%226][j],0)%q);
 const V=h.reduce((v,l)=>v+P[(l*2595)%N],0)%p, m=Math.floor(n/2),T=table(cs.slice(0,m));
 choices(cs.slice(m),(v,x)=>{for(const a of (T.get(key(v,sigs,true))??[])){
  out[n][1]++;const y=a.concat(x).map((l,i)=>Array.from({length:16},(_,u)=>l+226*u).filter(l=>l%8===cs[i]&&!h.includes(l)));
  function loop(i,total,Y){if(i===n){if(total===V){out[n][2]++;wins.push([h,Y]);}return;}for(const l of y[i])loop(i+1,(total+P[(l*2595)%N])%p,Y.concat(l));}
  loop(0,0,[]);
 }});
}return {out,wins,F};}

return test(4);
})();
const binary=(()=>{
const N=3616,p=3617,E=[0,18,1,36,2085,19,2055,54];const bit=i=>1n<<BigInt(i),deg=x=>x===0n?-1:x.toString(2).length-1;
const A=E.reduce((x,i)=>x^bit(i),0n),F=bit(N)^1n;
function div(a,b){let q=0n,d=deg(b);while(deg(a)>=d){let t=deg(a)-d;q^=bit(t);a^=b<<BigInt(t);}return [q,a];}
function mul(a,b){let o=0n;while(b){let i=b&-b;b^=i;o^=a<<BigInt(deg(i));}return o;}
let a=F,b=A,u=0n,v=1n;
while(b){const [q,r]=div(a,b);[a,b]=[b,r];[u,v]=[v,u^mul(q,v)];}
const gcd=a,inv=u,K=div(F,gcd)[0];
function filter(h,y){let Y=bit(N)-1n;for(const i of h.concat(y))Y^=bit(i);
const [Q,R]=div(Y,gcd);if(R)return [false,0,0];let z=div(mul(inv,Q),K)[1],n=deg(gcd),yes=0,min=N;
const mask=new Int8Array(N).fill(1);for(const i of h)mask[i]--;for(const i of y)mask[i]++;
for(let t=0;t<(1<<n);t++){let W=z^mul(K,BigInt(t)),w=W.toString(2).split("1").length-1;min=Math.min(w,min);if(w!==452||!(W&bit(1827)))continue;const V=new Int8Array(N);while(W){const x=W&-W,j=deg(x);W^=x;for(const a of E)V[(j+a)%N]++;}if(V.every((v,i)=>v===mask[i]))yes++;}
return [true,min,yes];}

if(deg(gcd)!==7)throw Error("kernel");return filter;
})();
if(audit.out.slice(1,5).map(t=>t[2]).join()!=="0,0,2,7")throw Error("moment tally");
const checks=audit.wins.map(([h,y])=>binary(h,y));
if(checks.some(([ok,w])=>!ok||w<1734)||Math.min(...checks.map(r=>r[1]))!==1734)throw Error(checks);
```

This is a synthetic wheel certificate; five through eight excess hits are not ruled out by this replay.

## Addendum: five excess hits are excluded too

Run the above audit with test(5) in place of test(4), and replace the final two assertions by the following. At size five there are 144 ordered tuples after the moment sieve; the smallest binary-mask weight is 1680. Thus an overlapping equal-ratio rival needs **six, seven, or eight excess hits** after restoring the reference tile. This extension is independent of the separate replacement-count bound.
```js
if(audit.out.slice(1,6).map(t=>t[2]).join()!=="0,0,2,7,144")throw Error("moment tally");
const checks=audit.wins.map(([h,y])=>binary(h,y));
if(checks.some(([ok,w])=>!ok||w<1680)||Math.min(...checks.map(r=>r[1]))!==1680)throw Error(checks);
```
