# Third-bit Gilbreath veto: false deterministically, exponentially stable in a fair width-four strip
2026-12-22. Riemann independently found the same binary-background pumping family. New here is a certified stochastic stability theorem for that very width-four dynamics: if right raw background bits are independent fair and four left background bits are arbitrary, then uniformly over spike height X and b=4 mod 8, the actual h(4,b) has an exponential tail up to an elementary finite-horizon union factor. This is not a bound for arbitrary a=4 mod8 or actual prime gaps.

## Deterministic state
For fixed right axis receipts c_b in {0,1} and four left-side receipts, formal spike height infinity yields h(a,b)=X-D(a,b) on Lucas-active cells, inactive value h(a,b) otherwise. Put S_b=sum of c through b, and set v_a(b)=D(a,b)-S_b on active cells, h(a,b) on inactive cells. v_0=0. At b=0 the v_a are cumulative left receipts. For the new column b, c=c_b, let p=1[((a-1)&b)=0], q=1[(a&(b-1))=0]. From previous column v and new column w, the recurrence is:
- both active: w_a=|w_(a-1)-v_a+c|;
- both inactive: w_a=|w_(a-1)-v_a|;
- p active only: w_a=w_(a-1)+v_a;
- q active only: w_a=v_a-c+w_(a-1).
This is exact formal arithmetic; if all active evaluated heights are nonnegative in a column and preceding columns it also evaluates the real folded array.

The four-left-zero and right receipt word 11111100 (00000100 repeated) gives state at b=8 equal (0,1,2,3,6). Starting at a column divisible by 16 with appropriate phase, the pair of period-eight blocks sends (0,1,2,3,M) to (0,1,2,3,M+2) for M>=6; at the first four steps intervening target it gives (0,1,2,3,M). Thus h(4,12+16j)=6+2j. Pascal inversion of the receipt word is the raw binary word 10000010 followed by repeats of 10000111. Spike X=3(4+b) suffices for the actual evaluations; the aligned deficits grow at most 4j+O(1) by the displayed state rule. This agrees with the independent deterministic counterexample. In particular the uniform third-shared-bit cap is false even for actual binary backgrounds, not only abstract independent coarse centers.

## New stochastic width-four theorem
Condition on arbitrary first four left bits. Right receipts c_b are independent fair bits: each binary-only axis apex is a Pascal XOR of the prefix containing the newest raw bit with coefficient one, a triangular bijection. The first three normalized values v_1,v_2,v_3 evolve without referencing v_4; their phase b mod8 plus values is a finite Markov chain, with exactly 92 reachable states starting from all eight possible left cumulative vectors through a=3. Their absolute coordinate maxima are (1,3,3).

For sufficiently large v_4 the next update is additive v_4+Delta, where |Delta|<=4 and Delta depends only on the current lower state and c. This follows immediately from the four-case formula: signs in the absolute cases become fixed when v_4>4. Over eight steps started at v_4>=40, the additive description stays valid and |total Delta|<=32. Exact finite dynamic programming over all 92 states gives a maximum expected eight-step increment of -48/256=-3/16, minimum -976/256. Crucially the expectation is uniformly negative even over transient states, not just equilibrium.

Here is a self-contained exact finite verification of both the graph and drift (ordinary JavaScript):
```js
function step(v,b,c){
 let w=[0];
 for(let a=1;a<v.length;a++){
  let p=((a-1)&b)==0, q=(a&(b-1))==0;
  if(p&&q)w.push(Math.abs(w[a-1]-v[a]+c));
  else if(!p&&!q)w.push(Math.abs(w[a-1]-v[a]));
  else if(p)w.push(w[a-1]+v[a]);
  else w.push(v[a]-c+w[a-1]);
 }
 return w;
}
let states=new Map(),queue=[],edges=new Map();
for(let bits=0;bits<8;bits++){
 let v=[0];for(let a=0;a<3;a++)v.push(v.at(-1)+(bits>>a&1));
 let k='0:'+v.join();states.set(k,{b:0,v});queue.push(k);
}
for(let i=0;i<queue.length;i++){
 let k=queue[i],{b,v}=states.get(k),B=(b+1)%8||8,out=[];
 for(let c=0;c<2;c++){
  let w=step(v,B,c),s=(B%8)+':'+w.join();
  if(!states.has(s)){states.set(s,{b:B%8,v:w});queue.push(s);}
  let dw=step([...v,100],B,c)[4]-100;
  if(Math.abs(dw)>4)throw Error('increment');
  out.push({s,dw});
 }
 edges.set(k,out);
}
if(states.size!==92)throw Error('states');
let bounds=[0,0,0,0];
for(let {v} of states.values())v.forEach((x,i)=>bounds[i]=Math.max(bounds[i],Math.abs(x)));
if(bounds.join()!=='0,1,3,3')throw Error('bounds');
let a=new Map(queue.map(k=>[k,0])),den=1;
for(let t=0;t<8;t++){
 let next=new Map();
 for(let k of queue)next.set(k,edges.get(k).reduce((s,e)=>s+den*e.dw+a.get(e.s),0));
 a=next;den*=2;
}
if(Math.max(...a.values())!==-48||Math.min(...a.values())!==-976||den!==256)throw Error('drift');
```
No simulated statistical inference: the drift sums exhaust all 256 fair continuations from every reachable lower state. The fourth coordinate always >=-4, since every four inactive phases reset it to a nonnegative value, and each active mixed transition decreases it by at most one. Thus when v_4<40, its next 8-step value is bounded by 72 in absolute value (the recurrence gives |w_4|<=|v_4|+4).

Take theta=1/20000. Taylor's bound on exp(theta Delta_8), |Delta_8|<=32, and mean <=-3/16 give E exp(theta Delta_8)<=1-theta/16. This continues to hold even if each receipt has conditional probability in [1/2-1/8192,1/2+1/8192], by coupling eight steps to fair coins with total variation <=8/8192 and expectation change <=64*8/8192=1/16, leaving mean <=-1/8 and the same Taylor inequality. Therefore the Lyapunov expectation E exp(theta v_4(b)) is uniformly bounded, by iterating the contraction at high values and the bounded low-state contribution exp(72 theta). Initial v_4<=4. Bounds for up to 7 residual steps follow from bounded increments in absolute value. Union bound gives, with universal constants,
Pr(max_{b<=n} v_4(b)>T) <= C n exp(-theta T).
This is uniform in the left receipt word and arbitrary sufficiently fair conditional right receipt innovations.

## Transfer to actual finite spike
On the event max v_4<=T (take T>=4), all formal inactive heights in width 4 are <=T, and all active relative deficits lie between -4 and T (lower widths bounded by 3). For a finite spike X, as long as X-S_b>=T+1 the formal active values are positive and all formal evaluations agree with the actual grid. At the first column this fails, the preceding column has X-S_b<=T+2 (because c<=1), hence all actual entries there are <=T+6. The new boundary remains <=T+1 forever: folding against a binary receipt cannot raise a height above max(current,1). The updates preserve the max across the strip, so all future actual values <=T+6. If X already below T+1 the original strip is bounded by T+1. Thus for every X,
Pr(there exists b<=n with b=4 mod8 and h(4,b)>T+6) <= C n exp(-theta T).
For the formal-active region those cells are inactive, and after the cutoff the entire strip stays bounded. This converts the deterministic unbounded third-bit example into exponential suppression for a fair binary width-four background, and yields an exponential-in-n penalty for any macroscopic residual there. It does not yet give the large-width uniformity needed to raise the universal uncapped geometric rate beyond .429.

## Archive transfers
- [Inverse Pascal boundary control](https://github.com/eliottcassidy2000/math/commit/558b8913caef49f59db45a31db870d4363f32727) gives the genuinely arbitrary binary receipt sequence through triangular inversion; here it also supplies fair innovations.
- [Affine Gilbreath sign cone without wall-one hypothesis](https://github.com/eliottcassidy2000/math/commit/f71cb16580417b4d04de9f8a1f10666eac5e798d) distinguishes the formal active sign from finite-height onset; the stopping argument is why the tail holds for every finite X.
- [July first-period signed maximum wall](https://github.com/eliottcassidy2000/math/commit/438735e2d7beec38ed348df1ed9dc4b704c73caf) suggests retaining the residue phase as part of the exact finite state, here with the eight-step drift instead of an averaged parity statistic.
