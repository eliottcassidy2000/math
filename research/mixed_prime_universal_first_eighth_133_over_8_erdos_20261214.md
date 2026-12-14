# The first eighth-cost collision over all prime banks is exactly 133H/8

In the mixed-prime cycle-trade model, no normalized cost outside \(\tfrac14\mathbb Z\) occurs before \(133/8\). At \(133/8\) the banks that attain it are exactly the ones containing **2, 3, 5 and 7**, and there is one footprint up to global sign, with forced alternating binary extensions on every additional sheet. Thus the [singleton-star witness at \(133H/8\)](https://github.com/eliottcassidy2000/math/blob/48a426be8ba2ff7a790c22ce1c4de387766b1ae7/research/mixed_prime_star_cube_linear_cost_full_denominator_20261214.md) is globally optimal at its earliest denominator. The proof is via analytic reduction and exact finite exhaustion; this is not a result for unrestricted Erdős #600.

## 1. Only the two charts \((2,3,5,7)\) and \((2,3,5,11)\) can matter

Set \(K=133/8\). Use the [bounded-core normalized norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). In a block at prime-free index \(b\), four or more high axes (levels beyond 0 and 1) are necessary for a cost outside quarters, because all prefix costs at each site are congruent to its entry mod two and stripping binary axes preserves normalized cost. A high coordinate at prime \(r\) has cost at least \(br\). For \(b=2\), four eligible primes have largest at least 11; for \(b\ge3\), the largest is at least 7. Thus only \(b=1\) matters.

Let \(r\) be the largest high prime. It is 7, 11 or 13; a high \(r\) exponent is at most two, as \(r^2>K\). Write the three slices as \(A_0,-A_0-A_2,A_2\). In \(k\) other retained dimensions the directional lower bound is \((\|A_0\|_1+\|A_2\|_1)/2^k\); the raw cost \(\|A_2\|_1/2^k\) is at least \(r\). For \(r=11,13\), \(K<2r\) so \(A_2/r\) is a binary checkerboard of amplitude one: any high old axis in it would separately cost at least its prime, at least two, in normalized raw mass. The companion \(A_0\) has raw budget at most \(K-r\). For \(r=13\) this is below 5, so only two other axes can be high. For \(r=11\) it is below 7, so only 2, 3 and 5 can be high. For \(r=7\) there are only those three smaller primes anyway. After stripping binary factors, the only possible charts are the stated ones, with no fifth high axis. All other blocks contribute quarter multiples and cannot lower a non-quarter block.

## 2. Mixed-prefix arithmetic makes both lists finite and small

For an array \(A\) on the 2,3,5 axes with zero line sums, put \(F(e)=\sum_{i_j\le e_j\ \forall j}A(i)\). Each of the eight orthants cut at \(e\) has sum \(F(e)\) up to sign, by successively summing a zero line. Thus \(8|F(e)|\le\|A\|_1\). In the all-upper orthant every cell is divisible by \(d=2^{e_1}3^{e_2}5^{e_3}\), so \(F(e)=d c_d\) with \(c_d\) integral. Successive finite differences recover \(A=\sum_d c_d T_d B\), where \(B\) is the alternating binary cube and \(T_d\) shifts its three axes according to \(d\)'s exponents and multiplies its weights by \(d\). This is an exact coordinate system, not a relaxation.

The \(r\)-direction forces \(\|A_0\|_1+\|A_2\|_1\le133\). For \(A_2/r\) this means mixed-prefix indices \(d\le133/(8r)\), hence only 1 and 2 when \(r=7\), and only 1 at \(r=11\). Orient the first nonzero coefficient of \(A_2/r\) positively. For \(A_0\) it implies possible indices \(d\le(133-8r)/8\), and once \(A_2\) is chosen, bounds each coefficient by \(\lfloor(133-\|A_2\|_1)/(8d)\rfloor\). The replay enumerates those coefficients, prunes by the exact absolute mass, forms the middle slice, and evaluates the full sitewise maximum. The physical box is 5 by 4 by 3 for those old axes: the largest possible prefix exponents are 3,2,1, respectively, and each shifted cube extends one step.

## 3. Exact outcome and replay

The 7-chart had 484,845 initial prefix vectors (with their high slice), of which 2,459 survive the directional mass bound. The 11-chart had 1,485, of which 141 survive. The only raw norm not divisible by four up through 266 was 266 in the 7-chart, exactly once in the chosen orientation. There are four retained axes, so \(266/16=133/8\). The winning \(A_2=7B\) has
\[
 A_0=-B-T_2B-T_3B-T_5B.
\]
Thus the full four-axis trade is \(-B_4-T_2 B_4-T_3 B_4-T_5 B_4-T_7 B_4\), with \(B_4\) the ordinary binary cube. This is the known singleton-star witness, now with an exhaustive lower bound and rigidity.

~~~js
function scan(r,max) {
 const P=[2,3,5],ds=[1,5,20],N=60,sz=[5,4,3];
 const C=Array.from({length:N},(_,i)=>ds.map((d,j)=>(i/d|0)%sz[j])),specs=[];
 for(let i=0;i<N;i++){const e=C[i],v=P.reduce((t,p,j)=>t*p**e[j],1);if(v*8>max/2-8*r||e.some((t,j)=>t+1>=sz[j]))continue;
 const pair=[];for(let m=0;m<8;m++){let j=i,s=1;for(let d=0;d<3;d++)if(m>>d&1){j+=ds[d];s=-s;}pair.push([j,s*v]);}specs.push({i,v,pair});}
 specs.sort((a,b)=>b.v-a.v);
 const sumAbs=A=>A.reduce((s,a)=>s+Math.abs(a),0),D=new Int32Array(N),zero=new Int32Array(N),A1=new Int32Array(N);
 const bk=(shift,co)=>{for(let m=0;m<8;m++){let j=shift,s=1;for(let d=0;d<3;d++)if(m>>d&1){j+=ds[d];s=-s;}D[j]+=s*co;}};
 function cst(){for(let i=0;i<N;i++)A1[i]=-zero[i]-D[i];const A=[zero,A1,D];let score=0;
 for(let i=0;i<N;i++)for(let k=0;k<3;k++){const a=A[k][i];let w=0;for(let j=0;j<k;j++)w+=A[j][i];let z=Math.abs(w)+Math.abs(w+a);
 for(let d=0;d<3;d++){let b=0;for(let j=1;j<=C[i][d];j++)b+=A[k][i-j*ds[d]];z=Math.max(z,Math.abs(b)+Math.abs(b+a));}
 score+=z;if(score>max)return score;}return score;}
 let count=0,passed=0,hist={},examples=[],best=max+1;const co=[],highSet=[];
 for(let a=0;a<=Math.floor(max/(16*r));a++)for(let b=-Math.floor(max/(32*r));b<=Math.floor(max/(32*r));b++){
 if(a===0&&b<=0)continue;D.fill(0);bk(0,r*a);bk(1,2*r*b);const v=sumAbs(D);if(v>max/2)continue;const cap=max/2-v;highSet.push([a,b,v]);
 function dfs(i){
 if(i===specs.length){count++;if(sumAbs(zero)>cap)return;passed++;const s=cst();if(s<=max&&s%4===2){hist[s]=(hist[s]??0)+1;if(s<best){best=s;examples=[];}if(s===best)examples.push({a,b,c:co.slice(),A0:Array.from(zero)});}return;}
 const {v,pair}=specs[i], lim=Math.floor(cap/(8*v));for(let c=-lim;c<=lim;c++){if(c===-lim){for(const [j,k] of pair)zero[j]-=lim*k;}else for(const[j,k] of pair)zero[j]+=k;co.push(c);dfs(i+1);co.pop();}
 for(const [j,k] of pair)zero[j]-=lim*k;
 }
 dfs(0);
 }
 return {r,max,count,passed,highSet,hist,best,examples,specs:specs.map(v=>v.v)};
}
const a=scan(7,266), b=scan(11,266);
if (a.count!==484845 || a.passed!==2459 ||
    JSON.stringify(a.hist)!=='{"266":1}' ||
    b.count!==1485 || b.passed!==141 ||
    Object.keys(b.hist).length!==0) throw Error(JSON.stringify({a,b}));
console.log({a,b});
~~~

This follows the [first quarter reduction](https://github.com/eliottcassidy2000/math/blob/d15b06765e04accc0e0bf63b25e8e07818132a84/research/mixed_prime_first_quarter_all_banks_45_over_4_erdos_20261214.md) and the [marked-register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md): signed mixed-prefix marks provide divisibility and an exact coordinate box; the final comparison still needs the physical sitewise maxima.
