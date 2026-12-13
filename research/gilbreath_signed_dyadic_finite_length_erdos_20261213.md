# Signed-dyadic even resets cannot have arbitrarily many prime gaps

**Theorem.** There is an absolute upper bound on the length of an admissible signed-dyadic even-phase reset packet. In particular this family cannot give arbitrarily long consecutive-prime reset packets. This strengthens the [five-prime periodic classification](https://github.com/eliottcassidy2000/abstract-structures/blob/2dceb93900ba456377e01997deff98fee726122a/abstract-concepts/gilbreath-optimal-reset-signed-prime-wheel.md) for the same family: a fixed wheel leaves three periodic classes, but the wheel needed to check actual prime admissibility grows with the packet length.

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
for all sufficiently large $d$. This is impossible. The factor $1.2$ is arbitrary between 1 and $1/\log 2$. The proof does not calculate the largest admissible length, does not cover other horizontal lifts of the same vertical reset, and does not give a second obstruction to the all-phase dyadic packets.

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

In particular after 84 gaps the wheel through 23 permits only residues $0,\pm1\pmod{3960}$; the intermediate wheels eliminate all the remaining $46\le d<84$ candidates, and this extended wheel excludes every $46\le d\le3958$. A starting prime at most 23 cannot be an exception in that range, since the first gap $2^{d+1}-2$ exceeds the starting prime (Bertrand). This finite window is independent of the asymptotic argument and is not an upper bound on the largest possible packet.
