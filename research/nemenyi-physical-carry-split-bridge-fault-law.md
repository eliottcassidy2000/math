# Physical decimal repairs of split carry basins: exact census and unbounded fault law

Consider normalized integers m=1 mod9 with at least one nonzero finite binary quotient witness. Let C=(m-1)/9. We mark the zero and all-one carries 0,C, using the *actual* 6/7 frame. A right-to-left input digit 6+b (b=0 or1) takes normalized carry c to floor((c+mb+6)/10); the actual output digit is (c+mb+6) mod10. A fault is an output outside {6,7}. The original carry is 6C+c. A shortest bridge minimizes fault count first, number of digits second. This is deliberately not a count of faults after subtracting six.

## All-length exact theorem for contiguous repunits

Let m=R_d=(10^d-1)/9 with d=9t+1, t>=1. The two marked basins split. The minimum literal fault count in either direction is **7t**, and the shortest bridge attaining that count has length **d-1=9t**. It is unique in either direction: the inputs are all 7s or all 6s, and their output blocks are respectively t copies of 654320987 or 790123456. Hence the minimum fault count of a split bridge is *unbounded*; the observed one-fault repairs at small m are not general.

The underlying identity applies to every contiguous R_d with d=1 mod3. On a binary input tape u (deviation from digit 6), put w_i=sum_(j=0..d-1)u_(i+j), and write v_i=literal output digit minus 6, so v in [-6,3]. The convolution carry k_i is an integer satisfying
w_i+k_(i+1)=10k_i+v_i. Since |w_(i+r)-w_i|<=r, the geometric carry formula gives
-6-1/9 <= e_i=w_i-9k_i <=3+1/9.
Hence the integer e_i lies in [-6,3]. The difference k_(i+1)-k_i belongs to {-1,0,1}, by the equation 9 Delta k=Delta w-Delta e. A rising carry implies e_i>=2 and hence v_i=e_i+1>=3; a falling carry implies e_i<=-5 and v_i=e_i-1<=-6. In either case the output is faulty. Carry changes are impossible at e_i=0,1. It follows that the literal digit is in {6,7} **if and only if w_i mod9 is 0 or1**, with no carry-size assumption or approximate threshold.

Extend any marked bridge by its constant input and output rails. Along it the rolling count w must traverse every integer from 0 to d or vice versa, one unit at most each step. The seven forbidden residues 2,...,8 appear at least t times each in that traversal, proving the lower bound 7t. The sharp length and uniqueness follow directly on the raw carrier: starting c=0 and feeding L ones produces floor((C+7/9)(1-10^-L)), the maximum attainable carry. It first reaches C at L=d-1 since 10^L >= (10^d+53)/63. Starting c=C and feeding zeros, the minimum after L steps is floor(2/3+(C-2/3)10^-L), first equal to zero at L=d-1 since 10^L>(10^d-64)/27. These inequalities hold for every d>=10. Changing one of those L input bits changes the pre-floor amount by at least m/10^L>1, so each shortest bridge is unique. The constant step input makes w monotonic and incurs exactly the forced seven residues once per nine, hence the lower bound is attained. The printed output blocks follow by direct division; checked independently for d=10,19,...,109 with arbitrary-size integers.

## Complete 14-digit split bridge census

The previous [binary quotient census](https://github.com/eliottcassidy2000/math/commit/7c508d5a6f10da818317c5cf5939799125469186) supplies exactly 21,787 normalized multipliers through 10^14 and 1,102 split cases satisfying m=1 mod9. On these splits all literal optimal costs are now computed in both directions. Counts of ordered minimum fault pairs (zero to all-one, all-one to zero) are:

{"7,7":16,"7,8":8,"8,8":79,"8,9":46,"9,9":204,"1,1":308,"2,2":56,"9,10":79,"10,10":204,"10,11":9,"11,11":70,"5,5":12,"6,6":1,"4,4":2,"5,4":4,"6,5":1,"3,3":3}

Of the 308 one-fault cases all have identical optimal length in the two directions; 299 have a unique shortest bridge each way. Their forward faulty digits are 19 cases of 4,134 of 5,139 of 8,16 of 9. The first one-fault nonunique case is 908181819091 (two optimal bridges each way of length 28). Across all splits, 147 have different minimum fault counts by direction, and 184 differ in fault count or optimal length. First asymmetry:

    m=11011111111
    0 -> C: 7 faults, length 12, 777777777767 -> 666443209877
    C -> 0: 8 faults, length 10, 6666666666 -> 7890123456.

First equal-cost length asymmetry: m=110111110111, eight faults both ways, lengths 13 and 14. Maximum fault count is 11; maximum optimal length is 82 at m=99179280180091, one fault each way.

Every returned witness was verified by the integer equation
m A + 6C + c_start = B + 10^L (6C+c_end)
for the actual digit words A,B and L the length. Counting faults was checked against the decimal output string, not the normalized binary residue.

## Why the shortest-path computation is exhaustive and inexpensive

Every forward-reachable carry from either endpoint has the form
floor(m A/10^r + (2/3)(1-10^-r) + c_start/10^r)
for a binary word A of length r. If d is the number of decimal digits of m and r>=d, the first term belongs to m K_0, with K_0 the binary Cantor set in [0,1/9]. Cover K_0 by 2^d cylinders of width 10^-d/9. The remaining additive terms lie in [0,7/9], because c_start<=C<=m/9<=10^d/9. Each enlarged interval has length <=8/9 and intersects at most two floor values. For r<d, fewer than 2^d input words exist. Therefore the entire forward graph, EVEN WHEN ALL OUTPUT DIGITS ARE ALLOWED, has fewer than 3*2^d vertices. This is a state bound, not a bound on the input's true length. For d<=14 it is less than 49,152, permitting lexicographic Dijkstra with edge weight 100000 per fault plus one per step. A shortest path is simple since every edge has positive weight. Any extra fault costs more than the maximal simple path length. All shortest ties are counted by integer path counts.

Complete replay: regenerate all accepted m by the quotient census at the preceding link and concatenate its list in A=[ [m,w,B], ... ]. This algorithm requires no arbitrary length cutoff.
```js
function reach(m){let C=(m-1)/9,Q=[0],S=new Set([0]);for(let i=0;i<Q.length;i++){let c=Q[i];if(c===C)return true;for(let b=0;b<2;b++){let t=c+m*b+6,d=t%10,y=Math.floor(t/10);if(d!==6&&d!==7)continue;if(!S.has(y)){S.add(y);Q.push(y)}}}return false}
function shortest(m,start,end){let base=100000,Q=[],D=new Map([[start,0]]),W=new Map([[start,1n]]),P=new Map();function push(x){let i=Q.length;Q.push(x);while(i){let j=(i-1)>>1;if(Q[j][0]<=x[0])break;Q[i]=Q[j];i=j;Q[i]=x}}function pop(){let x=Q[0],last=Q.pop();if(Q.length){let i=0;Q[0]=last;while(true){let j=2*i+1;if(j>=Q.length)break;if(j+1<Q.length&&Q[j+1][0]<Q[j][0])j++;if(Q[j][0]>=last[0])break;Q[i]=Q[j];i=j;Q[i]=last}}return x}push([0,start]);let settled=0;while(Q.length){let [cost,c]=pop();if(D.get(c)!==cost)continue;settled++;if(c===end){let U=[],V=[],t=c;while(t!==start){let [p,b,d]=P.get(t);U.push(b+6);V.push(d);t=p}return{faults:Math.floor(cost/base),len:cost%base,ways:String(W.get(c)),input:U.join(""),output:V.join(""),settled}}for(let b=0;b<2;b++){let t=c+m*b+6,d=t%10,y=Math.floor(t/10),w=(d===6||d===7?0:base)+1,n=cost+w,old=D.get(y);if(old===undefined||n<old){D.set(y,n);W.set(y,W.get(c));P.set(y,[c,b,d]);push([n,y])}else if(n===old)W.set(y,W.get(y)+W.get(c));}}throw Error("unreachable")}
let pairs={},split=0;
for(const [m] of A){
  if(m%9!==1||reach(m))continue;
  const C=(m-1)/9,x=shortest(m,0,C),y=shortest(m,C,0);
  const k=x.faults+","+y.faults;
  pairs[k]=(pairs[k]||0)+1;split++;
  for(const [s,e,r] of [[0,C,x],[C,0,y]]){
    const M=BigInt(m),K=BigInt(C);
    if(M*BigInt(r.input)+6n*K+BigInt(s)!==
       BigInt(r.output)+10n**BigInt(r.len)*(6n*K+BigInt(e)))throw Error("wrong bridge");
    if(r.output.replace(/[67]/g,"").length!==r.faults)throw Error("wrong fault count");
  }
}
if(split!==1102||pairs["1,1"]!==308)throw Error("census");
console.log(pairs);
```

## Historical crossovers and scope

- [March self-converse metagraph backbone](https://github.com/eliottcassidy2000/math/commit/76613231b66a6c262d7e6687ee683c6ac67b3c4d): clean components and bridges through the larger graph are distinct. Here 308 of 1102 split basins have one physical bridge fault, but other basins require many.
- [March complement-Walsh correction](https://github.com/eliottcassidy2000/math/commit/92b9901cd3939596c5a3c473202b28503b399a9a): actual complement signs depend on the marked component rather than an unrecorded projection. Here the literal 6/7 complement preserves clean edges and faults 4..9, but it is not a symmetry of all output digits 0..9, explaining the asymmetries once multiple faults are needed.
- [December fault-tolerant tournament triangle wheel](https://github.com/eliottcassidy2000/math/commit/52a261c3c851d05ada16a1a881617cd54fc4865b): an exact marked physical error budget is different from unmarked cycle data; this theorem measures minimum path repair rather than code distance.

These are digit dynamics in an exactly specified metric, not a theorem about unbounded six-runs or seven-runs in pi, nor a proof of the unrestricted square quotient conjecture.
