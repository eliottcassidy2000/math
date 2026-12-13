# Signed-dyadic even reset packets have maximal admissible length 34

**Theorem.** The admissible lengths of the signed-dyadic even-phase reset family are exactly 1–32 and 34. In particular the longest admissible length is 34, with exactly one sign word at length 34. No corresponding length-34 consecutive-prime packet is claimed. This strengthens the [five-prime periodic classification](https://github.com/eliottcassidy2000/abstract-structures/blob/2dceb93900ba456377e01997deff98fee726122a/abstract-concepts/gilbreath-optimal-reset-signed-prime-wheel.md) for the same family: a fixed wheel leaves three periodic classes, but the wheel needed to check actual prime admissibility grows with the packet length.

We follow the marked step from the [append-staircase wheel](https://github.com/eliottcassidy2000/math/commit/a81385fe24833f9b8a073fc3d09ce92c7884b452) and the [prime-ending flow atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md): the sign controls a phase and must not be quotiented out with absolute differences. The arithmetic mechanism here is additive drift, not the [primitive-root terminal-gap condition](https://github.com/eliottcassidy2000/math/commit/89a0edcbe365bd7f833ad7fc3ba55d0075d8a9da) for a different fastest-reset family.

## 1. The signed prefix freezes

Let $d$ be the number of half-gaps, $N=2^d$, $a_0=N-1$, and $a_i=a_{i-1}+\varepsilon_i2^{d-i}$ for $1\le i<d$. The five-prime wheel through 13 forces $d\bmod60$ to be $0,1,59$ for $d\ge46$. In fact for those lengths, **all but at most the last three signs follow one of these four strings**, each understood to repeat its final sign:

| Length residue | Backbone signs | Constant term $C$ of middle half-gaps |
|---|---|---|
| 59 | all plus | $2N-1$ |
| 0 | minus, then all plus | $N-1$ |
| 0 | plus, then all minus | $N-1$ |
| 1 | minus, plus, then all minus | $N/2-1$ |

The geometric sums give $a_i=C+\eta\,2^{d-i}$ with $\eta=1$ or $-1$ on at least the whole interval $2\le i\le d-4$. The certificate below augments the five-prime frontier with the set of matching backbones and the age of the first mismatch. For the three surviving classes, the full tagged frontier repeats at gap counts $25\to85$, $26\to86$, $24\to84$, respectively. In the repeating parts every mismatch age is at most three. This proves the claim at *all* long lengths; no extrapolation from a sign sample is used.

## 2. A drift veto for any odd prime

Write $s_t=2\sum_{i<t}a_i$ for the prime-site offsets. Let $p$ be odd and $h=\operatorname{ord}_p(2)$. Across any $h$ consecutive gaps of the backbone, the geometric part sums to zero modulo $p$, so
$
s_{t+h}-s_t\equiv 2Ch\pmod p.
$
Since $h\mid p-1$, this is nonzero unless $p\mid C$. If $ph\le d-6$, the middle interval contains the $p$ sites $s_2,s_{2+h},\ldots,s_{2+(p-1)h}$. With nonzero drift they visit **every** residue mod $p$. These sites are all greater than $p$ in a packet of positive primes: already the first gap is $2N-2$, and $p\le d$. Therefore a genuine prime packet has no exception for a site equal to the veto prime. Full admissibility (some missing offset residue at every prime) also requires
$
p\mid C,\quad\text{and hence}\quad h\mid d+e,\qquad
e=1,0,-1
$
in the three respective residue classes $59,0,1$. The shift is the same for every veto prime of that backbone.

## 3. Primitive divisors force a contradiction for sufficiently large lengths

For each $2\le h\le H=\lfloor1.2\log d\rfloor$, other than $h=6$, [Bang–Zsigmondy](https://zenodo.org/records/2131326) gives an odd prime $p_h\mid 2^h-1$ of order exactly $h$. This prime satisfies $p_h h<2^H H\le d-6$ for sufficiently large $d$, since $1.2\log 2<1$. Thus every such $h$ divides the same positive integer $d+e$. The omitted 6 does not affect the lcm once $H\ge6$, since both 2 and 3 are present. But by the [prime number theorem in Chebyshev form](https://dlmf.nist.gov/25.16),
$
\log \operatorname{lcm}(1,\ldots,H)=\psi(H)=(1+o(1))H>\log(d+1)
$
for all sufficiently large $d$. This is impossible. The factor $1.2$ is arbitrary between 1 and $1/\log 2$. This asymptotic form is the conceptual obstruction. The next section makes it effective without assuming an explicit prime number theorem. Neither proof covers other horizontal lifts of the same vertical reset, or the all-phase dyadic packets.

## 4. Reproducible tagged-frontier certificate and eight-prime check

A state carries the present gap, prime-site offset, and each prime's still unseen residues. Adding a sign updates the gap and next offset; delete the visited residue from each mask. The backbone tag can only shrink, and when it is empty its age increments. A repeated state set at the same step phase repeats deterministically. Clamping age is harmless for the test of whether it exceeds three.

~~~js
const mod=(a,m)=>(a%m+m)%m;
function classify(P,L,residues,tagged=false) {
  const W=P.reduce((a,b)=>a*b,1), pow=[1];
  for(let i=1;i<L;i++)pow.push(2*pow.at(-1)%W);
  if(2*pow.at(-1)%W!==1)throw Error("bad wheel period");
  const back={0:["-+","+-"],1:["-+-"],59:["+"]};
  const answer={pass:[],dead:0};
  for(const r of residues){
    const patterns=tagged?(back[r]||[]):[];
    let a=mod(pow[r]-1,W), s=2*a%W;
    let F=[[a,s,(1<<patterns.length)-1,0,
      ...P.map(p=>((1<<p)-1)&~1&~(1<<(s%p)))]];
    const seen=new Map(), peakByAge=[];
    let j=1;
    for(;F.length&&j<3*L+100;j++){
      peakByAge[j]=Math.max(...F.map(q=>q[3]));
      const key=(j%L)+":"+F.map(q=>q.join(",")).sort().join(";");
      if(seen.has(key)){
        const first=seen.get(key);
        answer.pass.push([r,first,j,Math.max(...peakByAge.slice(first,j))]);
        break;
      }
      seen.set(key,j);
      const step=pow[mod(r-j,L)], next=new Map();
      for(const [x,y,mask,age,...z] of F)for(const sign of [-1,1]){
        const v=mod(x+sign*step,W), t=(y+2*v)%W;
        const zz=z.map((m,i)=>m&~(1<<(t%P[i])));
        if(!zz.every(Boolean))continue;
        let mark=0;
        for(let i=0;i<patterns.length;i++){
          const p=patterns[i];
          if((mask&(1<<i))&&p[Math.min(j-1,p.length-1)]===(sign===1?"+":"-"))
            mark|=1<<i;
        }
        const row=[v,t,mark,patterns.length&&!mark?Math.min(age+1,50):0,...zz];
        next.set(row.join(","),row);
      }
      F=[...next.values()];
    }
    if(!F.length)answer.dead=Math.max(answer.dead,j);
    else if(j>=3*L+100)throw Error("missing repeat");
  }
  return answer;
}
const base=[3,5,7,11,13], lift=(old,L,M)=>
  Array.from({length:M},(_,i)=>i).filter(i=>old.includes(i%L));
const a=classify(base,60,lift([0],1,60),true);
const b=classify([...base,17],120,lift([0,1,59],60,120));
const c=classify([...base,17,19],360,lift([0,1,119],120,360));
const d=classify([...base,17,19,23],3960,lift([0,1,359],360,3960));
const J=JSON.stringify;
if(J([a.pass,a.dead])!==J([[[0,25,85,3],[1,26,86,3],[59,24,84,3]],46]))
  throw Error(J(a));
if(J([b,c,d].map(x=>[x.pass.map(q=>q[0]),x.dead]))!==
   J([[[0,1,119],47],[[0,1,359],63],[[0,1,3959],84]]))
  throw Error(J([b,c,d]));
~~~

In particular after 84 gaps the wheel through 23 permits only residues $0,\pm1\pmod{3960}$; the intermediate wheels eliminate all the remaining $46\le d<84$ candidates, and this extended wheel excludes every $46\le d\le3958$. A starting prime at most 23 cannot be an exception in that range, since the first gap $2^{d+1}-2$ exceeds the starting prime (Bertrand). This finite window bridges the small-length search to the following exact elimination.

## 5. Explicit bridge and exact maximum

Let $L_H=\operatorname{lcm}(1,\ldots,H)$. For every integer $H\ge41$, the [formally verified Chebyshev lower bound](https://isa-afp.org/entries/Chebyshev_Prime_Bounds.html) gives $\log L_H\ge0.9H$. Since $\log2<0.7$ and $0.2H-0.7-\log(H+2)>0$ at 41 and increases thereafter, this proves $L_H>(H+1)2^{H+1}+7$. Every $d$ between $H2^H+6$ and $L_H-2$ is excluded by Section 2 and Bang–Zsigmondy for all orders up to $H$. The intervals overlap consecutively by the displayed bound. Thus everything from $41\cdot2^{41}+6$ upward is excluded.

For the bridge from 3959 to this threshold, use selected explicit primitive primes, in increasing order of their sufficient activation length $hp_h+6$. Every active order divides the same $d+e$. If their lcm is $M$, the interval from that activation length through $M-2$ is excluded. The following replay verifies primality and exact order of each nominated prime, takes the lcm of the active orders, and checks that these intervals bridge without gaps:
~~~js
const pp=[[2,3],[3,7],[4,5],[5,31],[7,127],[8,17],[9,73],[10,11],[11,23],[12,13],[13,8191],[14,43],[15,151],[16,257],[17,131071],[18,19],[19,524287],[20,41],[21,337],[22,683],[23,47],[24,241],[25,601],[26,2731],[27,262657],[28,29],[29,233],[30,331],[31,2147483647],[32,65537],[33,599479],[34,43691],[35,71],[36,37],[37,223],[38,174763],[39,79],[40,61681],[41,13367]];
function gcd(a,b){return b?gcd(b,a%b):a;}
function prime(p){if(p<2)return false;for(let x=2;x*x<=p;x++)if(p%x===0)return false;return true;}
let M=1n, covered=3958n;
for(const [h,p] of pp.sort((a,b)=>a[0]*a[1]-b[0]*b[1])){
  if(!prime(p))throw Error("composite nominated prime");
  let a=2%p,o=1;while(a!==1&&o<h){a=2*a%p;o++;}
  if(a!==1||o!==h)throw Error("wrong order");
  M=M/gcd(M,BigInt(h))*BigInt(h);
  const start=BigInt(h*p+6);
  if(M-2n<=covered)continue;
  if(start>covered+1n)throw Error("bridge gap");
  covered=M-2n;
}
if(covered<41n*(1n<<41n)+5n)throw Error("short bridge");
~~~

For a packet of $d+1$ sites, primes larger than $d+1$ cannot veto admissibility. For $d<46$, checking each small prime exactly can be done by retaining the actual integer half-gap, the current site and the unseen masks, rather than reducing modulo a single product. This is exhaustive signed-prefix enumeration with exact pruning. The surviving counts for $d=1,\ldots,45$ and the unique length-34 word are verified below:
~~~js
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43];
function admissible(d){
  const P=primes.filter(p=>p<=d+1).map(BigInt), N=1n<<BigInt(d);
  const a=N-1n, s=2n*a;
  let F=[[a,s,P.map(p=>((1n<<p)-1n)&~1n&~(1n<<(s%p))),""]];
  for(let j=1;j<d;j++){
    const step=1n<<BigInt(d-j), next=[];
    for(const [v,t,m,w] of F) for(const sign of [-1n,1n]){
      const vv=v+sign*step, tt=t+2n*vv;
      const mm=m.map((q,i)=>q&~(1n<<(tt%P[i])));
      if(mm.every(Boolean))next.push([vv,tt,mm,w+(sign>0n?"+":"-")]);
    }
    F=next;
  }
  return F.map(q=>q[3]);
}
const arr=Array.from({length:45},(_,i)=>admissible(i+1));
if(JSON.stringify(arr.map(x=>x.length))!==JSON.stringify([1,2,3,6,6,11,15,26,17,21,14,28,14,32,32,44,6,15,24,40,9,11,4,8,9,10,7,7,2,5,6,4,0,1,0,0,0,0,0,0,0,0,0,0,0]))
  throw Error("signed enumeration");
if(JSON.stringify(arr[33])!==JSON.stringify(["+-+--+----+-++++++++++++++++++++-"]))throw Error("maximal word");
~~~

At non-admissible lengths $d\ge33$ the small-length sieve only uses primes at most $d+1$, and the other arguments use primes at most $d$ or 23. If a matching consecutive-prime packet started at one of those primes, its first gap $2^{d+1}-2$ would contradict Bertrand; if it starts above the veto prime, no site equal to that prime is possible. Thus the upper bound 34 applies to actual consecutive-prime packets in this family. The unique admissible word at length 34 is a tuple-shape result, not a prime occurrence or a wall transport theorem.
