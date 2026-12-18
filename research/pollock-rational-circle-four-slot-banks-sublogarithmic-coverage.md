# Four-slot Pollock banks with unbounded effective radix

For every M≥3 there is an interval of M consecutive integers whose members are all sums of the same number of **distinct positive tetrahedral numbers**, with fixed first and second index moments across the whole interval, using

    O(log M / log log M) summands and total index O(M^(1/3)).

The constants are absolute. The interval is constructed, not prescribed. In particular this does not prove the positive five-term conjecture. It improves the slot order of the fixed [seven- and eight-slot finite radix ladders](https://github.com/eliottcassidy2000/math/blob/4ac63e1366dd3526f4c17a338cfac0621a22aeb8/research/pollock-sparse-digit-gap-ladder.md). The mechanism is an exact rational-circle lift, rather than a search for longer consecutive digits in one small fiber.

## A four-slot fiber of controllable gap

Use centered index x, so f(x)=(x³−x)/6 is the tetrahedral number with usual index x−1. Fix an integer k≥4. Take t_j=(k+j)/(4k), j=0,…,k, and

    (u_j,v_j)=D·((1−t_j²)/(1+t_j²), 2t_j/(1+t_j²)),

where D is the least common multiple of 16k²+(k+j)² over all j. Then both coordinates are positive integers, u_j²+v_j²=D², and log D=O(k log k). The four indices

    3D−u_j, 3D+u_j, 7D−v_j, 7D+v_j

are distinct and at least 2, with sum 20D and squared sum 118D². Expansion of the four cubics shows the output is a fixed constant plus 4D·v_j². The function v_j²/D²=4t²/(1+t²)² has derivative between 1/2 and 4 on [1/4,1/2]. Thus the chain has exact width W=(12096/7225)D³ and maximum gap g between D³/(2k) and 4D³/k. Its effective radix 1+W/g is of order k, with only four indices per digit. This does not contradict short-fiber sparsity: both the height and the typical absolute gaps inside this digit bank grow.

Scaling every index by q multiplies every output difference by q³, since the linear term cancels between choices at fixed first moment. Translating every scaled index by a fixed c changes the output by a constant independent of j, since the quadratic and linear moments agree. Thus translating to keep every new block disjoint from earlier blocks has no effect on the gap certificate. This keeps the same sort of marked shift that the [two-rail Moore dictionary](https://github.com/eliottcassidy2000/math/blob/7112575b504a0db8f20572c0c49fce2aa2f676b5/research/pollock-moore-two-rail-octahedral-balls-and-first-deficit.md) needed, but here the retained marks give actual additive coverage.

## Uniform cube-root cost with a growing radix

Use eight consecutive digits of the earlier [distinct eight-slot seed](https://github.com/eliottcassidy2000/math/blob/42f61a2e34e85bfa843376085c9f025716d2be22/research/pollock-variable-scale-fifteen-digit-bank-and-distinct-thirteen.md). Scales 1,2,4,… yield a consecutive interval of length L_0, the first power of 8 at least g. Translating each new block above the largest earlier index preserves distinctness and costs only O(L_0^(1/3)) in total index (both the untranslated block sizes and accumulated translations are geometric). This uses O(log(g+1)) slots.

Suppose the current length is L. Scale the new four-slot bank by q≤floor((L/g)^(1/3)). Each translated interval overlaps or touches the next, so the new length is L+Wq³. Use the maximal scale while it does not reach M. On the last step choose the smallest allowed positive q with L+Wq³≥M. The full steps multiply L by at least 1+W/(8g), because floor(y)≥y/2 for y≥1. On the last step Wq³≤8 max(W,M−L), so the final length is at most 9M if W≤M. Retain any consecutive M totals.

The untranslated cost of a block is 20Dq=O((Wq³)^(1/3)) with an absolute constant. To see that global distinctness is also uniform, shift each new block by the previous maximum index. With t blocks added, the total charge is bounded by a constant times

    (t+1)L_0^(1/3) + Σ_i (t+1−i) (Wq_i³)^(1/3).

For the full steps before the last, endpoint lengths grow at least geometrically with ratio 2 once k is above an absolute constant, and all are at most M. The weighted sum is O(M^(1/3)) by convergence of Σ(j+1)2^(−j/3); the last block has that cost by the overshoot bound. This argument handles a last scale smaller than the preceding scale.

Choose k=max(4,floor(sqrt(log M))). For sufficiently large M this ensures W≤M and L_0≤M, since log W=O(k log k)=o(log M). The seed cost is O(k log k) slots; the full-stage cost is O(log M/log k) slots. Together these give the claimed O(log M/log log M). A fixed seed handles the bounded remaining M. Translating and scaling fixed-moment banks, then taking their disjoint union, keeps both moments identical across all choices. If an exact interval endpoint is not wanted the asymptotic height is optimal: a sum of tetrahedra with total index S is O(S³), and an interval of M positive outputs already contains a target at least M.

The same fixed-moment witnesses give arithmetic progressions of length M for distinct octahedra (step 4) and distinct cubes (step 6), because on the same centered indices O(x)=4f(x)+x and x³=6f(x)+x. This does not fill the missing residue classes on that fixed fiber.

## Exact replay

~~~js
function bank(k){
 const K=BigInt(k), gcd=(a,b)=>b?gcd(b,a%b):a;
 const den=Array.from({length:k+1},(_,j)=>16n*K*K+(K+BigInt(j))**2n);
 const D=den.reduce((a,b)=>a/gcd(a,b)*b,1n), f=x=>(x*x*x-x)/6n;
 const outputs=den.map((b,j)=>{
  const a=K+BigInt(j),u=D/b*(16n*K*K-a*a),v=D/b*8n*K*a;
  const indices=[3n*D-u,3n*D+u,7n*D-v,7n*D+v];
  if(indices[0]<2n||new Set(indices).size!==4||indices.reduce((s,x)=>s+x,0n)!==20n*D||
     indices.reduce((s,x)=>s+x*x,0n)!==118n*D*D)throw Error("moments");
  return indices.reduce((s,x)=>s+f(x),0n);
 });
 const W=outputs.at(-1)-outputs[0];let g=0n;
 for(let j=1;j<=k;j++){
  const d=outputs[j]-outputs[j-1];if(d<=0n)throw Error("order");if(d>g)g=d;
 }
 if(W*7225n!==12096n*D**3n || g*K>4n*D**3n || 2n*g*K<D**3n)throw Error("gap");
 return [D,W,g];
}
for(let k=4;k<=60;k++)bank(k);
console.log("57 exact banks checked");
~~~
