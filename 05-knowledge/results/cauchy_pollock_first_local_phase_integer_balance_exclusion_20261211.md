# An integral balance exclusion at the first all-prime-soluble Pollock phase

**Finite exact.** At the first locally soluble phase n=2 of the published shifted sixth-target lane, the target Nₘ+4 has **no** positive five-tetrahedron witness with all indices within radius 991100 of m. This excludes every index sum and every square-sum quotient in that box, despite the shifted lane having solutions over the reals and every p-adic field. It does not exclude a wider positive representation.

Use the [five-target bank](cauchy_pollock_five_consecutive_two_moment_fibers_20261211.md) and the [complete local spectrum](cauchy_pollock_first_shifted_square_sum_lane_modular_gate_20261211.md). At phase n=2 the original +2 clock gives

    m = 3919049724011,       Q⋆ = m+32264 = 3919049756275,
    Nₘ = 50160409713197802264256456971654486552.

Phases 0 and 1 do not pass the complete local test for the shifted lane; phase 2 does. The known +2 witness at this center has radius 991047. The four fixed witnesses have radius at most 127. Thus the first five targets share the displayed box, while the sixth cannot use it.

## 1. Exact box constraints, before any enumeration

Let S,Q,C be the sum, square sum, and cube sum of five offsets. The target identity is

    (3m²−1)S+3mQ+C=3m·32264+24.

In the given box, Q≤5R² and |C|≤RQ force S∈{0,−1} by direct comparison with 3m²−1 and −2(3m²−1). If S=0, the same cubic bound forces Q=32264: at Q=32263 even (3m+R)Q is too small, and at Q=32265 even (3m−R)Q is too large. The fixed-moment census with |vᵢ|≤179 then rules out C=24; the included replay regenerates all 3,072 lists. Thus every box witness would have S=−1 and

    Q=Q⋆+k,       C=23−3mk.

The crude bound |C|≤RQ first gives |k|≤ceil((R Q⋆+23)/(3m−R)). Refine it using the shape of the box slice. If either strict sign occurs only once, that side contributes at most R² and the other side at most (R+1)², too small for Q. So the median s leaves two positive and two negative extreme offsets. To bound |s|, reflect if necessary so the median is nonnegative, say u. The three nonnegative offsets have sum at most 2R+1, so 3u≤2R+1. The two larger offsets have square sum at most R²+(R+1−u)² (if u≤1, the trivial bound 2R² is enough). Hence

    Q ≤ 3R²+(R+1−u)²+u²
      ≤ 4R²+2R+1−2(R+2)u/3.

If |k|≤K and Qmin=Q⋆−K, this bounds |s| by L=floor(3(4R²+2R+1−Qmin)/(2(R+2))). The sum of the four extreme deficits R−|vᵢ| is at most Dmax=floor((4R²−Qmin+L²)/R). Finally

    |C| ≤ R²+R(4R²−Qmin+L²)+LR²,

by expressing C as R²S plus the sum of vᵢ(vᵢ²−R²). This improves K, and iterating the integer bounds gives **|k|≤2141, |s|≤15239, Dmax=10391**. No scale assumption about k was used.

## 2. Recover radii from the paired centers

Pair the four extreme offsets into two opposite-sign pairs. Write them as (r±A)/2 and (u±B)/2, where r,u are doubled centers and A,B doubled radii. Then t=r+u=−1−s, and after ordering pairs d=r−u≥0. The deficit bound gives d≤Dmax and both A,B between 2R−Dmax and 2R. Indeed each pair's center is a difference of its two deficits, and its doubled radius falls short of 2R by their sum. The previous [marked divisor identity](cauchy_pollock_sixth_position_pell_clock_and_joint_marks_20261211.md) with the shifted target gives

    d(A²−B²) = β+αk,
    β=(s+1)(2Q⋆−5s²+2s−3)+64,  α=2(s+1)−8m.

Also A²+B²=2(Q⋆+k−s²)−(t²+d²)/2. Thus for d>0 we recover the two candidate squares exactly when d divides β+αk, then check parity and the box. The d=0 branch needs β+αk=0; the replay finds none in the entire allowed range. For efficiency, |A²−B²|≤4RDmax bounds k to a window about floor(β/|α|), with half-width 1+ceil(4RDmax d/(8m−2(L+1))). This is a proved necessary window, not a cutoff chosen from observed results.

We also retain the earlier [joint 2–3–5 inventory](cauchy_pollock_first_shifted_square_sum_lane_modular_gate_20261211.md): k mod24 is 0,10,16,18, k mod5 is not 2, and the median s is one of the five entries in the unique mod5 inventory for that k. Because these are necessary for *any* offsets, this pruning does not assume the median is the exceptional 3-adic singleton. The replay checks 89,637,961 marked pairs (s,d), reconstructs 154,118 divisible k-candidates, and finds zero box witnesses. Exact integer congruences are used before trying square roots; candidate squares are checked with integer multiplication. The integer search addresses one specific box, not a Hasse-principle counterexample.

## Fresh archival transfers and current context

- [June's signed Boolean/type Möbius cut](https://github.com/eliottcassidy2000/math/commit/456d386927da6e1ba5b1706f914e32d13a71bfd5) separated a valid inequality on one stratum from an impossible identity. The median cut is just a proved inequality; treating it as an identity would wrongly throw away witnesses.
- [July's exhaustive primitive-diameter slice](https://github.com/eliottcassidy2000/math/commit/bfda156d0fad49aee9e785b2a3f605908fe8d84c) checked every bounded shape rather than selected examples. The bound on S first makes our finite box replay exhaustive across all shifts.
- [November's marked switching endpoint audit](https://github.com/eliottcassidy2000/math/commit/ae904975abbc3e14bd7524c3d58f97d1f201f95d) retained an endpoint vector before taking the quotient. Here s and d stay marked until the radii are checked, even though different marks can give the same cube/square pair.

Euclid's Dickson factor-degree census and the joint Kummer/torus refinements stress a difference central here: knowing about an order, a divisor, or local factor degrees does not reconstruct an integral witness. The report-cut and rooted tournament +2 results give similar cautions about legal support and finite height. No tournament or torus argument supplies a Pollock representation.

Next: search wider, or derive a uniform lower bound for this first locally soluble phase family without enumerating each box. The large-center proof obligation is the integer witness; all finite primes and the real place have already passed on 20/90 phases of the shifted chart.

## Exact replay
```js

function replay(R0=990853){
 const ck=(v,msg)=>{if(!v)throw Error(msg)};
 const m=3919049724011n,q0=32264n,qs=m+q0,R=BigInt(R0);
 const mod=(x,p)=>(x%p+p)%p,abs=x=>x<0n?-x:x;
 const fd=(x,y)=>x>=0n?x/y:(x-y+1n)/y,ceil=(x,y)=>(x+y-1n)/y;
 const qbox=5n*R*R,Scoeff=3n*m*m-1n;
 ck(3n*m*q0+24n+R*qbox<Scoeff && (3n*m+R)*qbox<2n*Scoeff,"sum channel");
 ck((3n*m+R)*(q0-1n)<3n*m*q0+24n && (3n*m-R)*(q0+1n)>3n*m*q0+24n,"fixed moment");
 const pair=new Map(),max=179;
 for(let a=-max;a<=max;a++)for(let b=a;b<=max;b++){
  const q=a*a+b*b;if(q>32264)continue;const key=(a+b)*32265+q;
  if(!pair.has(key))pair.set(key,[]);pair.get(key).push([a,b]);
 }
 let bounded=0;
 for(let a=-max;a<=max;a++)for(let b=a;b<=max;b++)for(let c=b;c<=max;c++){
  const q=32264-a*a-b*b-c*c;if(q<0)continue;
  for(const [d,e] of pair.get((-a-b-c)*32265+q)??[]){
   if(d<c)continue;bounded++;ck(a**3+b**3+c**3+d**3+e**3!==24,"fixed sum hit");
  }
 }
 ck(bounded===3072,"fixed census");
 let K=ceil(R*qs+23n,3n*m-R),L,D;
 for(let j=0;j<5;j++){
  const Q=qs-K;
  ck(R*R+(R+1n)*(R+1n)<Q,"not enough positive or negative extremes");
  L=3n*(4n*R*R+2n*R+1n-Q)/(2n*(R+2n));D=(4n*R*R-Q+L*L)/R;
  const C=R*R+R*(4n*R*R-Q+L*L)+L*R*R;K=(C+23n)/(3n*m);
 }
 const kmax=Number(K),lmax=Number(L),dmax=Number(D);
 const mm=new Int32Array(dmax+1),mq=new Int32Array(dmax+1),w=new Int32Array(dmax+1);
 for(let d=1;d<=dmax;d++){
  const a=BigInt(d);mm[d]=Number(m%a);mq[d]=Number(qs%a);
  w[d]=1+Number(ceil(4n*R*D*a,8n*m-2n*(L+1n)));
 }
 const ok=Array.from({length:2*kmax+1},(_,i)=>{
  const k=i-kmax;return [0,10,16,18].includes(mod(k,24))&&mod(k,5)!==2;
 });
 const masks=["013","012","","014","134"];
 function root(x){let v=Math.floor(Math.sqrt(x));while((v+1)*(v+1)<=x)v++;while(v*v>x)v--;return v;}
 const width=w[dmax]; let scan=0,tests=0,zeros=[],hits=[];
 for(let s=-lmax;s<=lmax;s++){
  const t=-s-1,P=-5*s*s+2*s-3,base=BigInt(s+1)*(2n*qs+BigInt(P))+64n;
  const coef=2n*BigInt(s+1)-8n*m,center=Number(fd(base,-coef)),s5=String(mod(s,5));
  if(t%2===0&&base%coef===0n&&abs(base/coef)<=K)zeros.push([s,Number(-base/coef)]);
  if(Math.abs(center)>kmax+w[dmax])continue;
  const bank=Array.from({length:width+1},(_,b)=>{const row=[];for(let k=Math.max(-kmax,center-b);k<=Math.min(kmax,center+b);k++)if(ok[k+kmax]&&masks[mod(k,5)].includes(s5))row.push(k);return row;});
  for(let d=t%2===0?2:1;d<=dmax;d+=2){
   scan++;
   const usable=bank[w[d]];if(!usable.length)continue;
   const hm=mod((s+1)*((2*mq[d]+P)%d)+64,d),lm=mod(2*(s+1)-8*mm[d],d);
   for(const k of usable){
    if((hm+lm*k)%d)continue;
    tests++;
    const H=base+coef*BigInt(k),W=2*(Number(qs)+k-s*s)-(t*t+d*d)/2,E=H/BigInt(d);
    ck(H%BigInt(d)===0n,"congruence");
    if(W<0||E>BigInt(W)||E< -BigInt(W))continue;
    const F=Number(E);if((W+F)%2)continue;
    const A=root((W+F)/2),B=root((W-F)/2);
    if(2*A*A!==W+F||2*B*B!==W-F)continue;
    const r=(t+d)/2,u=(t-d)/2;if((r+A)%2||(u+B)%2)continue;
    const v=[s,(r+A)/2,(r-A)/2,(u+B)/2,(u-B)/2], radius=Math.max(...v.map(Math.abs));
    const a=v.map(BigInt);
    ck(a.reduce((x,y)=>x+y*y*y,0n)===23n-3n*m*BigInt(k),"cubic");
    if(radius<=R0)hits.push({k,v,radius});
   }
  }
 }
 ck(!zeros.length,"D=0 needs a separate square check");
 return {R0,kmax,lmax,dmax,scan,tests,hits};
}

const out=replay(991100);
if(out.hits.length)throw Error("box witness");
console.log(out);
```
