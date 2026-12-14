# A prime can pass every marked residue check and still overshoot the Gilbreath wall

**PROVED necessary condition; FINITE-EXACT certificate through ten million half-gaps.** Consecutiveness is not interchangeable with primality of the listed points. Two tests sharpen that separation: changing one endpoint can leave the complete signed-fold and residue data unchanged, and omitting just one actual prime realizes the first unresolved low-origin profile.

## Same marked triangle, different integer outcome

Use normalized positive half-gaps. For an arbitrary fixed finite top prefix (a=(a_0,\ldots,a_{n-1})), let (r_0,\ldots,r_{n-1}) be the rightmost entry of each row of its difference triangle, and put (S=\sum r_j). The [archived exact next-gap fold criterion](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_gilbreath_next_gap_pascal_capacity_20261212.md) computes the new diagonal by comparing the appended half-gap successively with these entries.

If the appended gap is (S+c), (c\ge1), then before the comparison with (r_t) its live value is (c+\sum_{j=t}^{n-1} r_j>r_t). Every new comparison therefore strictly chooses the right parent, and the apex is (c). All earlier comparisons are unaffected. Consequently the two extensions (S+1) and (S+1+M) for any (M\ge2) agree on all the following data simultaneously:

- the exact original prefix and every earlier entry of the anchored left column;
- every fold direction, including ties off the new diagonal;
- all top values and every cell modulo (M).

Their final left cells are respectively (1) and (1+M). This is an exact collision in the observation chart, not a collision only after projecting to Rule 90 or after relaxing the comparison signs independently. It also quarantines all the higher-bit dyadic carry formulas: they correctly reconstruct their finite quotient, but the quotient is not a height certificate without a cap or an equivalent metric constraint.

## With genuine primes as every listed input

For a fixed prime prefix with last prime (q), if (p_* = q+2(S+1)) is prime and (\gcd(p_*,2M)=1), then [Dirichlet's theorem](https://people.math.harvard.edu/~elkies/M229.26/index.html) supplies infinitely many primes (p>p_*) with (p\equiv p_*\pmod{2M}). The two lists ending at (p_*) and (p) realize the collision above. The shared top-prime residues (\bmod 2M) imply shared half-gap residues (\bmod M) and, whenever the corresponding conductors divide (2M), shared fixed quadratic-character readings. The primality condition does not supply the missing upper bound.

For example, the exact prefix ((3,5,7)) has (S=1), giving (p_*=11), the actual next prime. For every modulus (M) coprime to 11 the prime collision follows. At half-gap precision (M=4), take (p=19): ((1,1,2)) and ((1,1,6)) have apex (1) and (5) with identical comparison directions and identical residues modulo 4 throughout. Only the first list is consecutive. The general lemma does not assert that (p_*) is prime for every prefix.

## The height-five profile can be faked by only one omission

[Gauss's forced-gcd tolls](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md) reduce an anchored height-five origin to the first two unit tolls, a zero bridge at height three, and a last unit toll on the parity-reset row. That exact profile is realized if *only one* prime is missing. From the consecutive block (3,5,7,11,13,17,19,23,29), omit 23. The resulting normalized gaps are

    (1,1,2,1,2,1,5).

All earlier normalized wall entries are binary. The final entry is 2 and comes from the height 5 at the far right, paying (1,1,0,0,0,1). Its initial triple is the reflection of ((5,1,2)), one of the forced patterns. The bridge is real, not a parity artefact; the missing condition is that the final gap must end at the *first* prime after 19 rather than any later prime.

This is complementary to [the locally admissible moving height-three square tail](https://github.com/eliottcassidy2000/math/blob/c7f94757721ca6c9eab182649994db79dc93187d/research/weil_gilbreath_admissible_persistent_low_orange_square_tail_20261214.md): the new control retains the actual fixed anchor and all listed points are prime. It does not exclude the height-five tier on the consecutive-prime tape. To use this tier in a proof, the zero bridge has to force a prime between the endpoints of the gap, or be rejected by another specifically consecutive-prime constraint.

## An anchored mod-three certificate for the height-five tier

Apply the forced-toll reduction in the cited Gauss note to an actual consecutive-prime cone of depth \(n\). All possible height-five arrivals have height two. Write \(r<n\) for the last odd wall index before \(n\). Gauss identifies it as the last odd-containing row of the full cone: on the transition to an all-even row every entry of the preceding row is odd. The final unit toll is paid at that row, not merely somewhere near it.

At time \(r\), just before this toll, the candidate cell has height three and has traced a zero-toll path from row two. By the same gcd identity, the full row-two slice in its backward cone is divisible by three. Equivalently, its \(r\) first-difference entries are all congruent to one another modulo three. At the initial three-gap packet, the two entries are \(1,4\) or \(4,1\), from the forced list \((4,5,1),(6,5,1),(5,1,2)\) and reflections. The shared residue is therefore **1**, not an unspecified residue class.

Write \(L(n)\) for the longest run of first-difference values congruent to one modulo three among the first \(n\) entries of that row. We have the necessary condition
\[
       L(n)\ \ge\ r .
\]
This compares the *whole possible moving bridge* with an independently computed, anchored Pascal time. The first-row residues are read from actual half-gap differences, not from the prime residue palette alone. The criterion uses no choice of turns. It is complementary to [the fixed-strip lookback cut](https://github.com/eliottcassidy2000/math/blob/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e/research/gilbreath_small_origins_mod_three_and_last_charge_blackout_20261214.md).

For the first **1,000,000** half-gaps beginning at \(3\) and ending at \(15{,}485{,}917\), the longest such run has length **20**, at zero-based first-difference indices 270898–270917. The exact prefix-by-prefix check finds \(L(n)<r\) at every even wall label with \(n\ge3\) in this range. Thus **no wall cell in the tested prefix can have an orange arrival from height five**, without evolving any dense integer triangle. This is not a full wall check, since origins above five are unrestricted. The truly infinite task is to exclude a qualifying first-row run at the last odd anchor time, or add more information on that moving run. The [unanchored all-wheel ramps](https://github.com/eliottcassidy2000/math/blob/46faf8508f8f85ad0c09a4b93f861b18cbf825c7/research/gilbreath_height_five_three_all_prime_ramp_bridges_20261214.md) and [two-sided Pascal bridge](https://github.com/eliottcassidy2000/math/blob/5caf2ff0d2269fdf6fb80a00546b8ce62d19b671/research/gilbreath_seed_five_two_sided_pascal_ramp_20261214.md) show why a bound on turns or a purely local wheel cannot stand in for that joint comparison. The one-deletion control above has \(L(6)=r=5\) and attains the necessary inequality.

The sieve and subset-XOR transform below are standalone. A bit in the wall transform is exactly the sum over the binary submasks of its address, by Lucas. The scan then uses only the running maximum of the first-row run length. Time after generating the primes is \(O(N\log N)\); space is \(O(N)\).

## Replay

```js
function triangle(a){
  const rows=[a], order=[];
  while(a.length>1){
    order.push(a.slice(1).map((v,i)=>Math.sign(v-a[i])));
    a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
    rows.push(a);
  }
  return {rows,order};
}
const canonical=x=>JSON.stringify(x);
for(let n=1;n<=5;n++) for(let m=0;m<4**n;m++){
  const a=Array.from({length:n},(_,i)=>1+((m>>(2*i))&3));
  const S=triangle(a).rows.reduce((s,r)=>s+r.at(-1),0);
  const U=triangle([...a,S+1]);
  for(const M of [2,4,11,35]){
    const V=triangle([...a,S+1+M]);
    if(canonical(U.order)!==canonical(V.order))throw Error('order');
    if(U.rows.some((r,i)=>r.some((v,j)=>(V.rows[i][j]-v)!==(j===r.length-1?M:0))))throw Error('lift');
    if(U.rows.at(-1)[0]!==1||V.rows.at(-1)[0]!==1+M)throw Error('apex');
  }
}
const gaps=p=>p.slice(1).map((v,i)=>(v-p[i])/2);
const isPrime=p=>p>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const actual=[3,5,7,11,13,17,19,23,29];
const deleted=actual.filter(p=>p!==23);
if(!actual.every(isPrime)||Array.from({length:27},(_,i)=>i+3).some(p=>isPrime(p)!==actual.includes(p)))throw Error('consecutive');
const rows=triangle(gaps(deleted)).rows;
if(canonical(rows.map(r=>r[0]))!==canonical([1,0,1,1,1,1,2]))throw Error('first orange');
let pos=0,siblings=[];
for(let d=rows.length-2;d>=0;d--){
  const [a,b]=rows[d].slice(pos,pos+2);
  siblings.unshift(Math.min(a,b));
  if(b>a)pos++;
}
if(gaps(deleted)[pos]!==5||canonical(siblings)!==canonical([1,1,0,0,0,1]))throw Error('ancestry');
const U=triangle(gaps([3,5,7,11])),V=triangle(gaps([3,5,7,19]));
if(!isPrime(19)||canonical(U.order)!==canonical(V.order)||U.rows.at(-1)[0]!==1||V.rows.at(-1)[0]!==5)throw Error('mod-four example');
```

```js
function certificate(N,limit){
 const sift=new Uint8Array(limit+1),p=[];
 for(let q=3;q<=limit&&p.length<N+1;q+=2)if(!sift[q]){
   p.push(q);if(q*q<=limit)for(let j=q*q;j<=limit;j+=2*q)sift[j]=1;
 }
 if(p.length!==N+1)throw Error('sieve limit');
 const h=p.slice(1).map((x,i)=>(x-p[i])/2),w=Uint8Array.from(h,x=>x&1);
 for(let b=1;b<N;b*=2)for(let n=0;n<N;n++)if(n&b)w[n]^=w[n^b];
 let latest=-1,run=0,max=0,maxRange=[],survive=[],lastBad=-1;
 for(let n=0;n<N;n++){
   if(n>0){run=Math.abs(h[n]-h[n-1])%3===1?run+1:0;if(run>max){max=run;maxRange=[n-run,n-1];}}
   if(n>=3&&w[n]===0&&latest<=max){survive.push([n,latest,max]);lastBad=n;}
   if(w[n])latest=n;
 }
 return {N,lastPrime:p.at(-1),max,maxRange,lastBad,survive};
}
const got=certificate(1000000,16000000);
if(got.lastPrime!==15485917||got.max!==20||got.maxRange.join()!=='270898,270917'||got.survive.length)throw Error(JSON.stringify(got));

```

## Independent packed replay through ten million half-gaps

Fermat independently derived the same residue-one condition and [checked through depth 1,048,575](https://github.com/eliottcassidy2000/math/blob/36bd981d6514f31aa8474d14da926d46b45bb17f/research/gilbreath_height_five_mod_three_bridge_linear_census_20261214.md). Extending the exact computation to **10,000,000** half-gaps, ending at prime **179,424,697**, still leaves **zero** surviving even wall depths. The longest qualifying row-one run is still **20**. The longest wall white run has **24** cells, at indices 1,451,839 to 1,451,862 inclusive. The smallest strictly positive separation between the previous odd index and the maximum row-one run is 1, attained at wall index 8 with comparison 7 versus 6. The packed sieve below and block butterflies are an alternative replay.

For a *first* even failure, [Gauss](https://github.com/eliottcassidy2000/math/blob/e66742deb5df4c5bc4284faa04eada42e350e3d8/research/gilbreath_first_even_failure_forces_rightmost_mod_three_strip_20261214.md) places the bridge at the extreme right and [Hardy](https://github.com/eliottcassidy2000/math/blob/b8f0e94662422db52fbdcbabd6841bf31f95bb7d/research/hardy_gilbreath_height_five_white_run_endpoint_20261214.md) further identifies the nonmultiple immediately before its row-two block. The anywhere-run scan here does not assume a first failure. The outstanding infinite issue is the exceptional alignment of a long moving run and a much longer white blackout. No asymptotic exclusion or check of higher origin heights is claimed.

```js
function scan(N,cap){
  const sieve=new Uint8Array((cap>>>4)+1);
  const marked=x=>sieve[x>>>4]>>((x>>>1)&7)&1;
  for(let p=3;p*p<=cap;p+=2)if(!marked(p))
    for(let x=p*p;x<=cap;x+=2*p)sieve[x>>>4]|=1<<((x>>>1)&7);
  const w=new Uint8Array(N),L=new Uint16Array(N);
  let pos=0,p0=3,h0=-1,run=0,max=0,maxRange=[],lastPrime=0;
  for(let p=5;p<=cap&&pos<N;p+=2)if(!marked(p)){
    const h=(p-p0)/2;
    if(pos>0){
      run=Math.abs(h-h0)%3===1?run+1:0;
      if(run>max){max=run;maxRange=[pos-run,pos-1];}
      L[pos]=max;
    }
    w[pos++]=h&1;p0=p;h0=h;lastPrime=p;
  }
  if(pos!==N)throw Error('cap');
  for(let b=1;b<N;b*=2)for(let i=0;i<N;i+=2*b)
    for(let j=i+b;j<Math.min(N,i+2*b);j++)w[j]^=w[j-b];
  let last=-1,white=0,whiteRange=[],survive=0,closest=[];
  for(let n=0;n<N;n++){
    if(w[n]){last=n;continue;}
    if(n-last>white){white=n-last;whiteRange=[last+1,n];}
    if(n>=3&&last<=L[n])survive++;
    if(n>=3&&(!closest.length||last-L[n]<closest[0]))closest=[last-L[n],n,last,L[n]];
  }
  return {N,lastPrime,max,maxRange,white,whiteRange,survive,closest};
}
const ten=scan(10000000,185000000);
if(ten.lastPrime!==179424697||ten.max!==20||ten.maxRange.join()!=='270898,270917'||ten.white!==24||ten.whiteRange.join()!=='1451839,1451862'||ten.survive||ten.closest.join()!=='1,8,7,6')throw Error(JSON.stringify(ten));
```
