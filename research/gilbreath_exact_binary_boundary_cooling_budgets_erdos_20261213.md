# Exact binary-boundary cooling budgets for marked finite strips

Take the right boundary $x_0(t)\in\{0,1\}$ as a prescribed binary word and update the $r$ columns to its left by $x_j(t+1)=|x_j(t)-x_{j-1}(t)|$. Initially the column heights are at most $H\ge2$. A bound in boundary **ones**, not clock time, is relevant for a prime run with long gaps between ones. The boundary column is specified by its *starting* prime; the trace of the gap immediately to its left is one of the driven columns, not the same input. This convention separates the two neighboring traces in the [span-86 replay](https://github.com/eliottcassidy2000/math/commit/e0014afcb042d00aeeddb411351165200eefc070).

The [atlas submask transport](https://github.com/eliottcassidy2000/abstract-structures/blob/b7c12b0c421f879221a67088377f017bad8fbbe3/abstract-concepts/gilbreath-marked-submask-cooling-transport.md) gives $(H-2)\sum_{j<r}2^{\operatorname{popcount}(j)}+r(r+1)/2$ as a sufficient count. An exact finite graph now gives the *optimal* count: for $H=5,r=4$ it is **16 rather than 37**; for $H=10,r=4$ it is **36 rather than 82**. This is independent of a promise about the positions of the zeros. No prime frequency or wall persistence is assumed.

## 1. Hot-state longest paths

Use a state for each vector in $\{0,\ldots,H\}^r$ with a nonbinary coordinate. An edge of weight $b\in\{0,1\}$ takes the simultaneous update with boundary input $b$, and is kept only if the new state is also nonbinary. All-binary states never return to this graph. The exact cooling budget $B(H,r)$ is one plus the maximum path weight, starting in any hot state (or in a specified initial state if one is given). A maximizing finite path is a sharp witness; the distinction between last surviving tick and first guaranteed cooling tick accounts for the one.

There is no positive-weight directed cycle. Repeat such a cycle as a driver, so the boundary has infinitely many ones. The first column reaches binary after at most $H-1$ of them and then cannot leave binary. If its trace later had only finitely many ones it would be eventually zero, hence so would its right driver by the marked identity $x_0(t)=x_1(t)\oplus x_1(t+1)$ in the binary regime. Induct toward the left. This contradicts repetition in the hot graph. Thus all strongly connected components contain only zero-weight internal edges; collapse these and take the longest path in the resulting DAG. This gives linear work in the explicit state graph. Alternatively, integer label relaxation starting at zero at every hot state terminates and is an exact certificate: every increased label is a realized path, and the final inequalities dominate all paths. This uses the [marked exact-versus-noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) in the sense that the resource is charged on its physical input, after the starting column and causal direction are marked.

## 2. A sharp closed form at width two, and an all-width lower construction

At width one $B(H,1)=H-1$. At width two, write the initial state as $(x,y)$ with $x$ nearest the boundary. If $x=0$, the first column spends alternate boundary-one ticks at zero and one, starting at zero. In particular $2(H-1)$ boundary ones suffice to cool $y$, and this many are needed with initial $(0,H)$ and a string of ones. If $x=1$, exchange the two phases, so the same upper bound holds. If $x=a\ge2$, the first $a-1$ boundary ones bring $x$ through $a,a-1,\ldots,2$ to 1. At each of those centers $c$, at least one fold acts on $y$; repeated folds at that fixed center preserve the bound $\max(c,M-c)$ once applied to a height at most $M$. Induct down the centers to see that $y\le Y=\max(2,H-\sum_{c=2}^a c)$ when $x$ reaches 1. After that, at most $2(Y-1)-1$ boundary ones suffice, by the $x=1$ phase. The total is at most $2(H-1)$. Thus $B(H,2)=2(H-1)$ for every $H$.

For general width, an explicitly registered pulse gives
$
B(H,r)\ge(H-1)2^{\lfloor\log_2 r\rfloor}.
$
Choose $j<r$ and prescribe the $j$-th column to be a binary pulse every $P>j$ slots, the first at $j$. Assign all the columns to its right by successive forward-time XOR differences. They are valid binary trajectories, and the right boundary has one impulse at each shift back by a submask of $j$, with no overlap among pulses. Initialize column $j+1$ at $H$. Up to its cooling tick it loses one for each pulse of column $j$. Immediately before the $(H-1)$-st such pulse, the right boundary has already supplied $(H-1)2^{\operatorname{popcount}(j)}-1$ ones, while the column is still hot. The maximum submask count among $j<r$ is $2^{\lfloor\log_2 r\rfloor}$. This supplies sharp lower witnesses for widths 1, 2 and every width-4 entry of the table; it gives no general sharp upper formula.

## 3. Exact finite budgets and replay

| cap H | 1 column | 2 columns | 3 columns | 4 columns | 5 columns |
|---:|---:|---:|---:|---:|---:|
|2|1|2|3|4|5|
|3|2|4|6|8|10|
|4|3|6|7|12|13|
|5|4|8|9|16|17|
|6|5|10|11|20|21|
|7|6|12|13|24|25|
|8|7|14|15|28|29|
|9|8|16|17|32|33|
|10|9|18|19|36|37|

Independently, [Shannon's finite calculation](https://github.com/eliottcassidy2000/math/commit/48e7ab57c2d4e3fdaa0a418400bc4c0e658b0ca4) gives the four-column cap-five value and the width-two formula. A concurrent [analytic propagation bound](https://github.com/eliottcassidy2000/abstract-structures/blob/40bb888fd62369cfde8b48ff91172050f8d1104d/abstract-concepts/gilbreath-binary-one-cap-erasure-front.md) proves sharpness at all dyadic widths and all widths at caps 2 and 3. Its threshold-by-threshold reverse closure gives the same finite graph answer; the SCC method here evaluates the entire weighted budget once, with a linear bound in the explicit graph size. The all-width pulse construction supplies another explanation for the dyadic lower bound. Nor can one restrict all maximizers to initial states with a single hot far column: at $H=5,r=5$ the optimum is 17, while the corresponding optimum from such restricted states is only 11 (the same relaxation with restricted initial states).

~~~js
function budget(H,r,oneHot=false) {
  const b=H+1,N=b**r, hot=new Uint8Array(N), initial=new Uint8Array(N);
  const adj=[new Int32Array(N),new Int32Array(N)];
  for(let state=0;state<N;state++){
    let s=state,w=1,u=0,v=1,a=0,c=0,allowed=true;
    for(let j=0;j<r;j++){
      const x=s%b;s=Math.floor(s/b);
      if(x>1)hot[state]=1;
      if(j<r-1&&x>1||j===r-1&&x!==H)allowed=false;
      a+=w*Math.abs(x-u);c+=w*Math.abs(x-v);w*=b;u=v=x;
    }
    adj[0][state]=a;adj[1][state]=c;initial[state]=allowed;
  }
  const labels=new Int32Array(N), queued=new Uint8Array(N), queue=[];
  labels.fill(-1);
  for(let s=0;s<N;s++)if(hot[s]&&(!oneHot||initial[s])){
    labels[s]=0;queued[s]=1;queue.push(s);
  }
  let answer=0;
  for(let k=0;k<queue.length;k++){
    const s=queue[k];queued[s]=0;
    for(let b=0;b<2;b++){
      const v=adj[b][s], next=labels[s]+b;
      if(hot[v]&&next>labels[v]){
        labels[v]=next;answer=Math.max(answer,next);
        if(!queued[v]){queued[v]=1;queue.push(v);}
      }
    }
  }
  return answer+1;
}
const want=[[1,2,3,4,5],[2,4,6,8,10],[3,6,7,12,13],[4,8,9,16,17],
 [5,10,11,20,21],[6,12,13,24,25],[7,14,15,28,29],[8,16,17,32,33],[9,18,19,36,37]];
const got=want.map((row,i)=>row.map((_,j)=>budget(i+2,j+1)));
if(JSON.stringify(got)!==JSON.stringify(want)||budget(5,5,true)!==11)
  throw Error("budget mismatch");
~~~

What remains for primes is to certify a binary boundary with enough ones for its actual marked location and an initial cap on the driven strip. A later orange pulse may reheat it after the binary window closes; the graph makes no assertion beyond that window.
