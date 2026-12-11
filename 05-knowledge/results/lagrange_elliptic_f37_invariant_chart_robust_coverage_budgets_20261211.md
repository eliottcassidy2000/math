# Exact robustness budgets for the two elliptic clocks at 37

**Proved.** Require at least t invariant binary charts to detect every
nonzero direction on the level-11 fiber at 37. The exact minimum sum of
extension degrees is

    3 ceil(3t/2).

If degrees divisible by three are forbidden, full coverage is impossible.
But after omitting the six order-seven directions of the beta-line,
the exact cost at depth r≥2 is

    max(ceil(3t/2), ceil(7t/6)) + 6 ceil(7t/6).

More generally in the second formula the first ceiling may use a different
target t_alpha for directions with nonzero alpha-coordinate, and the
two ceilings with denominator six may use t_beta for the retained
beta-line. The model is robust *detection*, not identification of which
direction was used. To survive e erasures take t=e+1; to separate the
all-zero miss vector and the detection vectors under up to e bit
replacements take t=2e+1.

## The two budgets

We use [Fermat's period formula](fermat_elliptic_f37_base_extension_tame_principal_periods_20261211.md)
and [Heraclitus's coverage rule](heraclitus_elliptic_f37_mixed_extension_chart_exact_joint_misses_20261211.md).
For a period P on an odd doubling cycle in the Frobenius quotient, a
binary sign chart misses at least one phase, and can miss exactly one.
The sequence alternates away from the chosen missed edge. If P is
divisible by a smaller odd a, one can also use a period-a sequence
with one missed phase mod a. Chart signs on the negative orbit are
chosen as their opposites.

On the beta-line at order seven the period is 3 for an extension degree
divisible by three and 1 otherwise. If q charts have degree divisible by
three, the average number of detections there is at most 2q/3. So
q≥ceil(3t/2), and these q charts cost at least 3q. To attain this, make
every chart degree three. Every period in every stratum is a multiple
of three (on the beta-line it is exactly three). Distribute the three
missed phases as evenly as possible per quotient doubling cycle.
At least q−ceil(q/3)=floor(2q/3) charts detect each point.

Now forbid multiples of three and omit order-seven points of the
beta-line. Let N be the number of charts and let u_i=v_7(e_i) for
their positive extension degrees e_i. On the order-seven alpha-line the
period is three regardless of the degree. Hence N≥A=ceil(3t_alpha/2).
On the order-49 beta-line the period is 7 if u_i≥1 and 1 otherwise.
Already this stratum requires at least B=ceil(7t_beta/6) charts whose
degree is divisible by seven, by averaging. So the degree sum is at
least max(A,B)+6B. There is no advantage to using deeper seven-power
degrees in this minimax question: the order-49 stratum only sees the
first power. This argument also gives the beta-only cost 7B.

For attainment use B degree-seven charts and max(A,B)−B degree-one
charts. On every stratum with a nonzero alpha-coordinate, use one common
degree-one quotient to name the three phases for *all* charts (a
degree-one invariant sign is also degree-seven invariant). Balance the
misses across those phases. On the retained beta-line use the period
seven of each degree-seven chart and balance their seven missed phases.
The degree-one charts may be arbitrary invariant signs on that line;
they do not detect there. The two constructions are independent because
the alpha-coordinate being zero is invariant under doubling, Frobenius,
and negation. At one erasure the full depth cost is 9. At one adversarial
bit replacement it is 15, or 29 for the restricted bank with no
multiple of three and the six shallow directions omitted.

## Nested periods: exact worst-point overlap, not just a pair test

More generally suppose the extension subgroups form a chain, and on a
fixed joint orbit their doubling periods have the form a·ell^u_i for
one fixed odd a and odd prime ell. On that orbit, the minimum possible
*maximum* number of simultaneous misses is

    ceil(sum_i 1/(a·ell^u_i)).

The volume lower bound is immediate. For sharpness, name phases
compatibly up the quotient chain. Choose a phase origin independently
on each coarsest doubling cycle; for a finer cycle lift any point whose
coarse phase is zero. Phase reduction is then compatible because each
map sends one doubling step to one doubling step. Choose opposite
signs on the negative cycles. The missed phase of chart i is now a
cylinder of volume 1/(a·ell^u_i) in a root partition of size a followed
by an ell-ary tree. Place these cylinders without overlap within each
of B bins, where B is the displayed ceiling. Allocate largest
cylinders first. When handling volume v, all earlier cylinders in a
bin occupy an integer multiple of v and align with the v-cells. If
no bin has a free v-cell, every bin is full, contradicting the total
volume bound. Forgetting the bin labels gives maximum overlap ≤B.
This proves exact multi-miss robustness for nested clocks; coprime
families need not obey this volume-only formula.

## Replay

The test constructs actual Frobenius orbits of the split 7-power
torsion module through depth three. It checks sign covariance,
negative pairing, and both optimal guarantees for t=1 through 12
(28,806,768 chart/point checks).

```js
const mod=(x,n)=>(x%n+n)%n;
function pow(a,e,n){let r=1;while(e){if(e%2)r=r*a%n;a=a*a%n;e=Math.floor(e/2)}return r}
function phaseAt(r,e){
 const n=7**r,N=n*n;
 let al=1;while(mod(al*al-3*al+37,n))al+=7;
 const be=mod(3-al,n),a=pow(al,e,n),b=pow(be,e,n);
 const mul=(z,s,t)=>s*(z%n)%n+n*(t*Math.floor(z/n)%n);
 const neg=z=>mod(-(z%n),n)+n*mod(-Math.floor(z/n),n);
 const Q=new Int32Array(N),phase=new Int32Array(N).fill(-1),sign=new Int8Array(N),P=new Int32Array(N);
 for(let x=1;x<N;x++)if(!Q[x]){
  let y=x;do{Q[y]=x;y=mul(y,a,b)}while(y!==x)
 }
 for(let x=1;x<N;x++)if(Q[x]===x&&phase[x]<0){
  let y=x,C=[];
  do{C.push(y);phase[y]=C.length-1;sign[y]=1;y=Q[mul(y,2,2)]}while(y!==x);
  for(let i=0;i<C.length;i++){const z=Q[neg(C[i])];if(phase[z]>=0)throw Error("negative cycle");phase[z]=i;sign[z]=-1;P[z]=P[C[i]]=C.length}
 }
 return {Q,phase,sign,P,N,n,neg,A:z=>mul(z,a,b),D:z=>mul(z,2,2)};
}
function read(T,x,m,j){
 const y=T.Q[x];if(T.P[y]%m)throw Error("incompatible phase");
 return T.sign[y]*(mod(T.phase[y]-j-1,m)%2?-1:1)
}
let checks=0,depthChecks=0;
for(let r=1;r<=3;r++){
 const E=[null,phaseAt(r,1),null,phaseAt(r,3),null,null,null,phaseAt(r,7)];
 for(let t=1;t<=12;t++){
  const A=Math.ceil(3*t/2),B=Math.ceil(7*t/6);
  for(const mode of [0,1]){
   if(mode&&r===1)continue;
   let min=Infinity, Bmin=Infinity;
   for(let x=1;x<E[1].N;x++){
    const al=x%E[1].n,be=Math.floor(x/E[1].n);
    if(mode&&!al&&be%(7**(r-1))===0)continue;
    let detects=0;
    for(let j=0;j<A;j++){
     if(mode&&!al&&j>=B)continue;
     const e=!mode?3:j<B?7:1,T=mode&&al?E[1]:E[e],m=mode&&!al?7:3;
     const z=read(T,x,m,j%m);
     if(read(T,E[e].A(x),m,j%m)!==z||read(T,T.neg(x),m,j%m)!==-z)throw Error("invariance");
     if(z!==read(T,T.D(x),m,j%m))detects++;
     checks++;
    }
    if(detects<t)throw Error(["coverage",r,t,mode,x]);
    min=Math.min(min,detects);
    if(!al)Bmin=Math.min(Bmin,detects)
   }
   if(min!==t||(mode&&Bmin!==t))throw Error("sharp");
   depthChecks++;
  }
 }
}
console.log({checks,depthChecks});
```
