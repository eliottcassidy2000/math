# A linear-time attractor round for finite Collatz endpoint certificates

The [five-block scan](https://app.slack.com/archives/C0CR5PHT4LR/p1796994391692869) at the large finite inverse precision gives an upper drift candidate 738/365. There is an exact alternative to continuing the numerical horizon orbit to see whether it equals that endpoint. Once a one-step supersolution is in hand, compute a binary attractor in linear time; either it immediately certifies something, or descend on its marked states and repeat. The method decides exactness versus strict improvement of any certified rational upper endpoint in the finite inverse game. It has **no claimed uniform bound on the number of rounds**, and neither tests nor proves integer Collatz convergence.

## One round

Use the [reverse doubling Bellman scan](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_ternary_exact_lookahead_games_20261211.md). Let T_q be the retained-state max–min operator with integer gap costs q times the gap. Suppose U is integer and Q(U)<=U where Q=T_q-p. For a subset S of retained states define

    K(S) = { y : Q(U-1_S)(y) < U(y) }.

K is monotone. Let S_* be its least fixed point, i.e. the closure from the empty set. If h rounds of this Boolean iteration have marked S, then Q^h(U)<=U-1_S: induction uses monotonicity, integrality and Q(U)<=U. Thus U-1_(S_*) is a supersolution and provides an upper bound on a finite numerical iterate. This latter statement matters. Simply lowering a supersolution by a global constant does not certify a slope improvement.

At the fixed numerical base U, evaluate each expanded payoff B(v) once. Its update is the minimum of the wait value or the strip offer at 2v, plus q. When terminal payoffs decrease by 0 or 1:
* An expanded B(v) decreases by 1 iff **some tied minimum** decreases by 1, so the node is OR.
* T_q(U)(y) decreases by 1 iff **every tied maximum** among its three lifts decreases by 1, so at a tight state the node is AND.
* A retained state with Q(U)(y)<U(y) is a seed, regardless of the other marks.

A nonoptimizer at an integer distance at least one cannot change this binary criterion; it can at most join a tie. The waiting subgraph alone is acyclic on tight edges, since a tight wait lowers B by exactly q going in the dependency direction. Hence the Boolean OR graph implements the expanded optimal response without enumerating the gap choices.

Each mark is processed once by a queue, with counters at the AND nodes. The reversed consumers can be generated rather than stored: an expanded value B(v) can feed B(v/2) through a tight wait, and its sole retained class v mod M through any tight max; a retained mark y feeds the strip offer at 1+3y, potentially marking its predecessor. Thus each round uses O(M) operations and memory, not repeated numerical Bellman sweeps to follow the propagation depth. A safe horizon label uses one at strict seeds, takes the maximum child label plus one at an AND, and copies the first available child label at an expanded OR. The largest retained label h gives Q^h(U)<=U-1_(S_*). It need not be the smallest possible h.

## Exact endpoint or strict improvement

If S_* is empty, then Q(U)=U: this is an eigenpotential certifying drift p/q. If S_* is all states, then Q^h(U)<=U-1 gives the certified upper rate p/q-1/(q h).

If the closure is proper and nonempty, replace U by U-1_(S_*) and repeat. Keep a sum H of the recorded horizons. If the current potential ever lies below U_initial-1 at every state, then Q^H(U_initial)<=U_initial-1 and p/q-1/(qH) is certified. This algorithm terminates in one of the two outcomes. If the drift equals p/q, a translated integer eigenpotential is a finite lower bound for all descending U, forcing a fixed point in finitely many rounds. If it is strictly smaller, there is no eigenpotential at p/q. Some coordinate then decreases without bound; because every lift can reach any retained state in a positive gap at most 2M, Q(U)(y)<=2Mq+min U-p uniformly. Any coordinate that stayed bounded below would eventually be a strict seed on every round, a contradiction. Thus every coordinate eventually goes below its original value. One can use the same logic with the corresponding dual operations for a lower endpoint.

For the five-block scan specifically, any base h at or beyond 512 has the certified 730-step shift bound. The single streaming minimum of 365 A_(h+j)-738 j for 0<=j<730 is a one-step U: monotonicity moves the minimum forward, and the lost first endpoint is replaced by its no-larger 730-step successor. Only this envelope and the current numerical vector need be retained, not the 730 snapshots. The pending computation at that precision is the queue/decrease run, not a claimed improved rate.

## Finite checks

The queue closure and its horizon labels were compared against independent repeated evaluation of K(S) in 352 integer setups across one through seven retained ternary digits. The checks included 15 empty, 103 proper nonempty, and 234 full closures. The reported safe h was also tested directly by h numerical updates in every setup.

~~~js
function game(d){
const m=3**d,n=3*m,U=Array.from({length:m},(_,i)=>i).filter(i=>i%3),P=Array.from({length:n},(_,i)=>i).filter(i=>i%3),I=(n+1)/2;
const offer=u=>u%3===1&&((u-1)/3)%3?(u-1)/3:-1;
function step(A,q){let B=Array(n).fill(Infinity),v=1;
for(const u of P)if(offer(u)>=0&&(offer(v)<0||A[offer(u)]<A[offer(v)]))v=u;
for(let k=0;k<P.length;k++){let off=offer(v),w=v*I%n;B[w]=q+Math.min(B[v],off<0?Infinity:A[off]);v=w;}
let out=Array(m).fill(0);for(const y of U)out[y]=Math.max(B[y],B[y+m],B[y+2*m]);return [out,B];}
function closure(A,p,q){const [F,B]=step(A,q),size=n+m,rev=Array.from({length:size},()=>[]),left=new Uint8Array(size),seen=new Uint8Array(size),rk=new Int32Array(size),todo=[];
function mark(j,r){if(!seen[j]){seen[j]=1;rk[j]=r;todo.push(j);}}
for(const y of U){
if(F[y]>A[y]+p)throw Error("not upper");if(F[y]<A[y]+p){mark(y,1);continue;}
for(let b=0;b<3;b++){let v=y+m*b;if(B[v]===F[y]){rev[m+v].push(y);left[y]++;}}
}
for(const v of P){const u=2*v%n,z=offer(u);if(B[u]+q===B[v])rev[m+u].push(m+v);if(z>=0&&A[z]+q===B[v])rev[z].push(m+v);}
for(let i=0;i<todo.length;i++){const j=todo[i];for(const k of rev[j])if(!seen[k]){let r=rk[j]+(k<m);if(k<m){rk[k]=Math.max(rk[k],r);if(--left[k]===0)mark(k,rk[k]);}else mark(k,r);}}
const S=U.filter(y=>seen[y]);return [S,Math.max(0,...S.map(y=>rk[y]))];}
function slow(A,p,q){const S=new Set();for(;;){const B=A.map((x,y)=>x-(S.has(y)?1:0));const [F]=step(B,q);let a=S.size;for(const y of U)if(F[y]-p<A[y])S.add(y);if(S.size===a)return S;}}
return {m,U,step,closure,slow};}

let counts=[0,0,0,0];
for(let d=1;d<=7;d++){
 const {m,U,step,closure,slow}=game(d),[a,b]=[[0,0],[4,1],[3,1],[8,3],[5,2],[5,2],[12,5],[44,19]][d];
 let v=[Array(m).fill(0)];for(let t=1;t<=129;t++)v.push(step(v.at(-1),1)[0]);
 for(let plus of [0,1,2]){
  const p=a+plus,q=b;let A=v[90].map((x,y)=>Math.min(...v.slice(90,90+b).map((z,i)=>q*z[y]-p*i)));
  for(let k=0;k<19;k++){
   if(k){let j=U[(k*89+31)%U.length];A[j]++;const [Y]=step(A,q);if(U.some(y=>Y[y]>A[y]+p)){A[j]--;continue;}}
   let [S,h]=closure(A,p,q),S2=slow(A,p,q);
   if(S.length!==S2.size||S.some(y=>!S2.has(y)))throw Error("mismatch");
   let x=A;for(let i=0;i<h;i++)x=step(x,q)[0].map(z=>z-p);
   if(S.some(y=>x[y]>=A[y]))throw Error("horizon");
   counts[0]++;counts[S.length===0?1:S.length===U.length?3:2]++;
  }
 }
}
if(counts.join()!=="352,15,103,234")throw Error(String(counts));
~~~
