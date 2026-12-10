# Bare-modulus constraints at the unequal-block Erdős #7 frontier

This combines [Shannon's unequal-block prime product](https://github.com/eliottcassidy2000/math/commit/d11e2bebfd4ef4a4586942b18c1390790eb405e4) with [Euler's two-coordinate composite hull](https://app.slack.com/archives/C0CR5PHT4LR/p1796907541829919) and [the bare/double relaxation](erdos7_shallow_ternary_bare_prime_double_frontier_20261210.md). For hypothetical distinct odd covers at ternary depth at most two:

- At five live leaves and exactly 14 repeats, **all 14 must be bare**, at least one prime must double, and the prime-cofactor count is 6–9.
- At five live leaves, no 5 repeat, and exactly 21 repeats, at least 20 must be bare. If exactly 20 are bare, at least one prime must double and the prime count is 10–12.
- At eight live leaves and exactly 40 repeats, at least 39 must be bare. If only 39 are bare a prime must double. The prime count is 15–22.
- At eight live leaves, no 5 repeat, and exactly 57 repeats, all 57 must be bare and the prime count is 23–28.

These are structural restrictions at current lower bounds, not claims of covers or new absolute cofactor minima.

## Certificate

Use weights u and v on full and short leaves, with u≤v≤2u (the certificate uses 3:4, 8:11 and 10:13). The worst factors for a prime of weight w in the three ordered categories (nonbare, bare no double, bare double allowed) are
`f₀=(1−w)^v, f₁=(1−w)^(3u+v), f₂=min(f₁,(1−2w)^u(1−w)^(2u),(1−2w)^v(1−w)^v).`
For nonbare just one depth-two visit is possible. With no double a full block plus the last visit on a short block is heaviest. The double-allowed options are Shannon's four placements, with the smaller straight-cross counts omitted. The ratios f₁/f₀ and f₂/f₁ are decreasing. For the second assertion divide each alternative by f₁: its logarithmic derivative has affine numerator of nonpositive slope in w, and the function equals 1 at w=0. Its clipping by 1 is therefore nonincreasing. Taking the minimum preserves this. Hence exchange places the heaviest primes into the highest category first.

Write the sum of the selected bare composite weights as W and selected nonbare composite weights as V. A bare composite contributes to the full/short pair in its weight times the downward closure of the convex hull of (0,3),(3,1),(4,0). A nonbare contributes to the analogous single-visit triangle. Give the largest weights to bare composites: if K₀⊆K₁ are the single/bare convex bodies and x≥y≥0, then xK₁+yK₀ contains yK₁+xK₀ by moving the excess single mass into the larger body. The upper boundary of the resulting Minkowski sum is
`(0,3W+V), (3W,W+V), (4W+V,0).`
On this boundary maximize (537/2000+x/(ν−2))^((ν−2)u)(537/2000+y/2)^(2v), by the same two separate AM–GM tests. On each segment the log derivative has a linear numerator, so endpoints and one rational interior candidate suffice. Enumerate the prime count and number of bare primes to check the survival inequality exactly. The replay tests each excluded budget and lists the prime counts surviving the indicated relaxation. No digits at later primes are bounded.

```js
const f=(a,b=1)=>[BigInt(a),BigInt(b)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d];
const sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const cmp=([a,b],[c,d])=>a*d-c*b;
const pow=([a,b],n)=>[a**BigInt(n),b**BigInt(n)];
const N=4000, cap=80, tau=f(1463,2000);
const cp=p=>p===5?750:p<25?700:p<100?670:600;
const ps=[], cs=[];
for(let q=5;q<=N;q+=2)if(q%3){
 let n=q, primes=[];
 for(let p=5;p*p<=n;p+=2)if(n%p===0){primes.push(p);while(n%p===0)n/=p;}
 if(n>1)primes.push(n);
 let w=f(1,q);for(const p of primes)w=mul(w,f(1000,cp(p)));
 (primes.length===1&&primes[0]===q?ps:cs).push({q,w});
}
for(const a of [ps,cs]){
 a.sort((x,y)=>cmp(y.w,x.w)>0n?1:cmp(y.w,x.w)<0n?-1:0);
 if(cmp(mul(pow(a[cap-1].w,4),f(N**3)),f(1))<=0n)throw Error("unaccounted tail");
}

const comp=x=>sub(f(1),x), div=([a,b],[c,d])=>c>0n?[a*d,b*c]:[-a*d,-b*c];
const C=[f(0)];
for(let j=0;j<80;j++)C.push(add(C.at(-1),cs[j].w));
function allowed(L,R,omit,B,D,u,v){
 const P=omit?ps.filter(x=>x.q!==5):ps, lo=L-2, l=lo*u,r=2*v,T=l+r;
 const Z=[f(1)],M=[f(1)],N=[f(1)];
 for(let j=0;j<R;j++){
   const w=P[j].w,a=comp(w),b=comp(mul(f(2),w));
   const s0=pow(a,v), s1=pow(a,3*u+v);
   const s2=[s1,mul(pow(b,u),pow(a,2*u)),mul(pow(b,v),pow(a,v))]
    .reduce((a,b)=>cmp(a,b)<0n?a:b);
   Z.push(mul(Z.at(-1),s0));M.push(mul(M.at(-1),div(s1,s0)));N.push(mul(N.at(-1),div(s2,s1)));
 }
 const F=x=>mul(x,f(1,lo)), S=x=>mul(x,f(1,2));
 function mass(X,Y,dx,dy,z){return mul(pow(add(X,mul(dx,z)),l),pow(add(Y,mul(dy,z)),r));}
 const capMemo=new Map();
 function bound(n,b){
   const key=n+":"+b;
   if(capMemo.has(key))return capMemo.get(key);
   const W=C[b], V=sub(C[n],W), d=f(537,2000);
   const o=[[f(0),add(mul(f(3),W),V)],[mul(f(3),W),add(W,V)],[add(mul(f(4),W),V),f(0)]];
   let out=f(0);
   for(let k=0;k<2;k++){
      const [x,y]=o[k],[xx,yy]=o[k+1];
      const X=add(d,F(x)),Y=add(d,S(y)),dx=F(sub(xx,x)),dy=S(sub(yy,y));
      const cand=[f(0),f(1)];
      if(dx[0]&&dy[0]){
       const n=mul(f(-1),add(mul(f(l),mul(dx,Y)),mul(f(r),mul(dy,X))));
       const z=div(n,mul(f(T),mul(dx,dy)));
       if(cmp(z,f(0))>0n&&cmp(z,f(1))<0n)cand.push(z);
      }
      for(const z of cand){let w=mass(X,Y,dx,dy,z);if(cmp(w,out)>0n)out=w;}
   }
   capMemo.set(key,out);return out;
 }
 const out=[];
 for(let i=0;i<=R;i++)for(let b=0;b<=Math.min(i,B);b++){
   const left=mul(mul(Z[i],M[b]),N[Math.min(b,D)]);
   if(cmp(left,bound(R-i,Math.min(R-i,B-b)))<0n){out.push(i);break;}
 }
 return out;
}
const tests=[
 [5,14,false,13,14,3,4],[5,14,false,14,0,8,11],
 [5,21,true,19,21,3,4],[5,21,true,20,0,8,11],
 [8,40,false,38,40,10,13],[8,40,false,39,0,10,13],
 [8,57,true,56,57,10,13],
 [5,14,false,14,14,10,13],[5,21,true,20,21,3,4],
 [8,40,false,40,40,10,13],[8,57,true,57,57,10,13]
];
const actual=tests.map(args=>allowed(...args));
const expected=[[],[],[],[],[],[],[],[6,7,8,9],[10,11,12],[15,16,17,18,19,20,21,22],[23,24,25,26,27,28]];
if(JSON.stringify(actual)!==JSON.stringify(expected))throw Error('unexpected certificate');
console.log(actual);
```
