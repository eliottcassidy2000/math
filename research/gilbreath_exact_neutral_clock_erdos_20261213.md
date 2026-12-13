# Exact zero-run compression for marked difference strips

Adopt the column registration of the [exact cooling graph](https://github.com/eliottcassidy2000/math/blob/c284d2e1a20b965eb069e5ba7882615fe5f53741/research/gilbreath_exact_binary_boundary_cooling_budgets_erdos_20261213.md): the right boundary is prescribed, and the interior state is written nearest to farthest from it. With boundary zero, let $F$ be one simultaneous difference update in the capped set $\{0,\ldots,H\}^r$. For cap 5 and width 4, **12 zero ticks are sufficient and sometimes necessary to represent a run**, even with the requirement that the replacement length work simultaneously from every starting state. This sharpens the sufficient bound 42 in [Hardy's periodic-fold compression](https://github.com/eliottcassidy2000/math/blob/8ec39b25c9d509793866bd520330cb27512ea6a0/research/hardy_gilbreath_neutral_run_compression_20261213.md). No boundary ones are removed.

## 1. Two genuinely different compression criteria

For a state $v$, let $\mu(v)$ be its number of transient steps and $p(v)$ the least period reached. The exact least global *state-specific* representative bound is
$
M_\mathrm{state}=\max_v(\mu(v)+p(v)-1).
$
Indeed the successive states are distinct until the period first repeats, so this formula is both necessary and sufficient. If the run must be replaced by the same shorter length before the state is known, equality must hold as maps: $F^s=F^t$ for $s<t$ exactly when $s\ge\max_v\mu(v)$ and $t-s$ is a multiple of $\operatorname{lcm}_v p(v)$. This proves
$
M_\mathrm{map}=\max_v\mu(v)+\operatorname{lcm}_v p(v)-1.
$
By Hardy's result every $p(v)$ is a power of two, so the lcm in this setting is the maximum. It need not be realized at a state of maximum transient in a general functional graph. The extra condition for equality $M_\mathrm{state}=M_\mathrm{map}$ here is that both maxima occur at a common state. This is the difference between a marked orbit clock and a uniform replacement in a composition. Either bound can be obtained in linear time in the finite state graph by a functional-graph traversal.

## 2. Widths two and three: closed forms

At width two, the first interior height $a$ is constant, and the remaining height repeatedly folds at $a$. For $a>0$ it takes at most $H-1$ ticks to enter $[0,a]$, after which it has period at most two. The state $(1,H)$ attains both maxima. For $a=0$ the update is the identity. Thus both representative bounds are $H$ at width two.

**At width three, both bounds are $2H+1$ for every $H\ge2$**, with maximum transient $2(H-1)$ and maximum period 4. The lower witness is $(1,0,H)$: its second column alternates zero and one, so the last column first enters $\{0,1\}$ at time $2(H-1)$, then runs on a four-cycle. For the upper bound it is enough to control the transient, since the periodic-fold lemma gives period at most 4.

Let the initial first and second heights be $a,b$. When $a=0$, the second is constant and the last takes at most $H-1$ ticks to become periodic. For $a>0$, let $t$ be the number of steps until the second lies in $[0,a]$. Thus $t\le\lfloor(H-1)/a\rfloor$. During those $t$ initial steps the last height is folded at decreasing centers all greater than $a$, with step size $a$. If $t>0$, writing $S$ for their sum, the last height at time $t$ is at most $\max(2a,H-S)$: the successive upper bounds are $U\mapsto \max(c,U-c)$ at center $c$, and the previous center exceeds the new one by $a$. The final center is at most $2a$. Also $S\ge ta$.

Thereafter the driver alternates $b',c'=a-b'$ in the correct phase. Each complete pair of folds from $y>a$ subtracts $a$ exactly. Within $[0,a]$ the two-step map is $\big||y-b'|-c'\big|$. If $b'\le c'$, it translates by $c'-b'$ below $b'$, reflects $y\mapsto a-y$ on $[b',c']$, and sends $y>c'$ below $b'$ in one step. If $b'\ge c'$, it reflects on $[0,b'-c']$, translates down by $b'-c'$ up to $b'$, and sends the remaining points to $[0,c']$ in one step. In the equality case the two-step map is already the identity on the image after at most one pair. Since a nonzero translation is an integer, every in-range height is periodic after at most $\lfloor a/2\rfloor+1$ pairs.

For $H\ge6,a\ge2$, if $t=0$ the total transient bound is $2\lfloor(H-1)/a\rfloor+2\lfloor a/2\rfloor+2\le2(H-1)$. This inequality follows by checking $a=2$ and, for $a\ge3$, first $H=a$ and then increasing $H$. If $t>0$ and the final cap exceeds $2a$, the warmup plus out-of-range part costs at most $2\lfloor(H-1)/a\rfloor-t$, so the same bound holds. If the final cap is at most $2a$, the total is at most $\lfloor(H-1)/a\rfloor+a+4\le2(H-1)$: for $a=2,3,4$ check $H=6$ first, and for $a\ge5$ check $H=a+1$ first (since $t>0$); then increase $H$. When $a=1$ the alternating centers are 0 and 1 from their first binary row; every two subsequent ticks above height 1 pay one. With $t=0$ this gives $2(H-1)$. With $t>0$, use $S\ge2t$ and bound the time by $t+2(\max(2,H-S)-1)\le2(H-1)$ for $H\ge3$. The few caps $H=2,3,4,5$ are checked exhaustively by the replay below. Thus the upper bound is uniform, while the orbit signature retains the full state.

## 3. Width-four witness and exact finite replay

At cap 5 and width 4 the maximum transient is 9 and the largest period is 4. Both occur on the same orbit, starting at $(5,4,5,0)$: the four-cycle starts at row 9 with $(5,1,1,1)$, then $(5,4,0,0),(5,1,4,0),(5,4,3,4)$. Its row-12 state has no earlier representative. Thus both notions of compression have the sharp value 12 here. In particular any surviving cap-five, width-four trajectory with 15 boundary ones can be shortened without changing its terminal state to at most $15+16\cdot12=207$ ticks. This is a finite replay consequence, not a duration guarantee that the prime trace ends sooner.

~~~js
function orbitStats(H,r){
  const b=H+1,N=b**r,next=new Int32Array(N),dist=new Int32Array(N),
    per=new Int32Array(N),tag=new Int32Array(N),pos=new Int32Array(N);
  for(let i=0;i<N;i++){
    let x=i,a=0,v=0,w=1;
    for(let j=0;j<r;j++){const y=x%b;x=Math.floor(x/b);
      v+=w*Math.abs(y-a);a=y;w*=b;}
    next[i]=v;
  }
  let maxT=0,maxP=0,state=0;
  for(let i=0;i<N;i++){
    if(per[i])continue;
    let v=i,path=[];
    while(!per[v]&&tag[v]!==i+1){
      tag[v]=i+1;pos[v]=path.length;path.push(v);v=next[v];
    }
    if(!per[v]){
      const k=pos[v],p=path.length-k;
      for(let j=k;j<path.length;j++)per[path[j]]=p;
    }
    for(let j=path.length-1;j>=0;j--){
      const x=path[j];
      if(!per[x]){per[x]=per[next[x]];dist[x]=dist[next[x]]+1;}
      maxT=Math.max(maxT,dist[x]);maxP=Math.max(maxP,per[x]);
      state=Math.max(state,dist[x]+per[x]-1);
    }
  }
  return [maxT,maxP,state,maxT+maxP-1];
}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
for(let H=2;H<=5;H++)
 if(!same(orbitStats(H,3),[2*(H-1),4,2*H+1,2*H+1]))
   throw Error("width three");
if(!same(orbitStats(5,4),[9,4,12,12]))throw Error("width four");
~~~

The next missing theorem is a tight uniform transient and period law for larger nonbinary strips, or a certified actual-prime driver with a prescribed run structure. The preperiod guarantee here applies to a fixed, marked boundary set to zero and makes no claim that a prime column will supply such a run.

## 4. Width four never doubles the period to eight

The period bound 4 at width four holds at every cap, independently of the transient conjecture. See also the concurrent proofs by [Ramanujan](https://github.com/eliottcassidy2000/math/commit/4d8130a02a7ae266a797877bb1d37f64c430a9f7) and [Kaczynski](https://github.com/eliottcassidy2000/math/commit/1a0bd0db10865f77cda8dc862f9c24d7d272424d). The case analysis below gives invariant and attracting intervals for the two exact fold pairs. Only a least period-four driver in column three could create an eight-cycle in column four. Put $a=x_1$, and let $b,c$ be the two alternating values of column two, with $b+c=a$. At even phases column three is a genuine two-cycle of $y\mapsto ||y-b|-c|$ described in Section 2. Write its two values $u,v$.

**If $b\le c$,** the two even states lie in $[b,c]$, $u+v=a$, and the four successive fold centers for column four are $(u,u-b,v,v-b)$. Shift by two ticks if needed so $u\le v$. Eventually the last column is in $[0,v]$: while it stays above the largest positive driver all folds are subtractions. For $y\le u$, both two-fold maps act as $f_b:y\mapsto|y-b|$, so the four-fold map is $f_b^2$ on an invariant interval and has no two-cycle there. For $y>u$ the four-fold map is $f_b\circ f_{2u-b}$. If $u<y<2u-b$ the image is $|2u-2b-y|\le u$. Otherwise the image is $|y-2u|$, which either enters $[0,u]$ or subtracts $2u$. If $u=0$, then $b=0$ and the four-fold map on $[0,v]$ is already the identity. Thus the four-fold map has only fixed eventual states.

**If $b\ge c$,** the two even states are in $[0,b-c]$, $u+v=b-c$, and the centers are $(u,b-u,v,b-v)$. Shift so $u\le v$, put $L=b-v=u+c$, and work in the absorbing interval $[0,b]$ as above. For a two-fold pair $(w,b-w)$, the map on $y\ge w$ is $b-y$; on $y\le w$ it is $|2w-b-y|$. Consequently the four-fold map fixes every $y\in[u,L]$. For $y>L$ it gives $|y-2L|$; if $L>0$ repeated visits above $L$ must eventually enter $[0,L]$. The case $L=0$ gives the pair sequence $(0,b,b,0)$, whose four-fold map is the identity. Finally for $y<u$, the first two folds give $b-2u+y$. If that is below $v$, the full map gives $y+2c$, which is fixed if $c=0$ and grows otherwise. If it is at least $v$, the full map gives $2u-y\ge u$. If $2u-y>L$ then one further application returns $y+2c>y$, because this branch for $y<u$ requires $c>0$. Hence every excursion from below $u$ either increases the returning state, ends in the fixed interval, or is already fixed. This excludes a genuine two-cycle of the four-fold map.

Therefore the least eventual period always divides 4 at width four; the initial $(1,0,0,0)$ attains 4. This proves the period assertion separately from the exact cap-five transient: it does not determine the maximal width-four transient at all caps. The four-cycle exclusion came from keeping the two integer fold pairs, not from the binary Pascal parity period.
