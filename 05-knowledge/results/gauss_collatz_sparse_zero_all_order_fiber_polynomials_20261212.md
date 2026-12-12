# Sparse-zero Collatz fibers: polynomial counts at every zero budget

**Proved, December 12, 2026.** Fix b≥2 zero steps in shortcut Collatz prefixes and let a vary over the number of odd steps. Let F_j(a) count the equal-carry classes of size j. For every fixed b, all F_j are eventually polynomials in a, with

    F_2(a) = a^(b−1)/(b−1)! + O_b(a^(b−2)),
    F_j(a) = O_b(a^(b−2))  for every j≥3.

The first coefficient has a concrete explanation: to leading order, all encounters share b−2 high zeros, then one pair of zeros collapses into one at the preceding 3-adic level. Bigger classes cannot arise at that order. The same finite transfer computes the exact polynomials and exceptional prefix for each b. Separately, **every** equal-carry class agrees above the full marked prefix for every common suffix, and there is an upper bound on the damage window depending on b alone. This extends the scope of [Nemenyi's sparse-zero calculations](https://github.com/eliottcassidy2000/math/commit/8facfcaa88c94e419254dbfb928918cc853f3975) and [Ramanujan's exact four/five-zero census](https://github.com/eliottcassidy2000/math/commit/fd116b6ffcff7c15f8da5dac691e5b4a707c8644), which the replay below recovers at four. It is not a convergence statement.

## Exact finite transfer and its degree

In coordinate x+1 the normalized offset of a prefix is S=Σ 2^i q^(j_i), q=2/3, with 0≤j_0≤...≤j_(b−1)≤a the counts of earlier ones. Distinct words give distinct S: otherwise their sources for the same terminal value would agree and have two different prefixes. Since 0<S≤2^b−1, a class modulo the integers has at most 2^b−1 members.

Compare k distinct prefixes by sweeping the levels j=a,...,1 downwards. In each prefix keep the number R of unplaced zeros; choosing t zeros at this level puts in the coefficient 2^R−2^(R−t). For each prefix relative to the first let c be the difference of those coefficients. A running integer u (starting at zero) must satisfy u+c divisible by 3, and the next carry is 2(u+c)/3. At level zero take all remaining zeros, with no divisibility condition. This is exactly Horner elimination of the denominator of a polynomial at q: at every positive level the top term must have coefficient divisible by 3, or its negative 3-adic valuation survives. Lexicographic order on the high-to-low allocation lists counts each k-subset once; equality at all positive levels would force equality at the zero level, so the order flags must all have become strict.

Put K=2^b−1. All carries have absolute value at most 2K. Every transition except a self-loop at all-zero carry either spends some unplaced zeros, or multiplies a nonzero carry by 2/3. There can be at most kb steps spending zeros and at most (kb+1)floor(log_3(2K)) other non-loop steps: a nonzero integer carry shrinks its 3-adic valuation by one each such step. Thus the generating function in a is a finite sum over loop-stripped accepting paths, each contributing z^L/(1−z)^t where L is its non-loop length and t counts its available self-loop states.

Between successive zero-carry states on a stripped path, the positive-level contributions of all words over that block are exactly equal as real numbers, since they generate zero outgoing carry from zero input. Each nonempty block therefore consumes at least one zero from **every** word. There are at most b returning blocks, and equality forces one zero per word in each. These single terms then have the same weight and same level. For distinct words, b returning blocks are impossible, so t≤b. This proves eventual polynomial degree at most b−1 for every k-subset moment with k≥2. For explicit numerator computations with denominator (1−z)^b it suffices to compute coefficients through kb+(kb+1)floor(log_3(2K))+b.

## The unique leading family

If there are b−1 returning blocks, each word has just one extra zero to spend beyond its mandatory one per block. Before the first block with unequal consumption, the indices are aligned. If every returning block uses one per word, the remaining single terms cannot differ by an integer: they have a common weight and q^j has distinct values in (0,1]. If a returning block uses two per word, their level pairs must coincide. Indeed q^k+2q^l with k<l has leading 3-residue 2 at valuation −l; a two-at-one-level expression is 3q^k=2q^(k−1). Two unequal-level sums of the same value have the same l and then the same k; a repeated-level sum cannot equal an unequal-level sum, because after matching the term of leading valuation, the latter has an additional strictly positive term.

Thus the first nontrivial block has one-versus-two consumption. With aligned indices, its equality must be 2q^(l−1)=q^l+2q^l. As soon as this happens, the two words' next available zero indices differ by one. They cannot return together again: if both spend one, powers of two of unequal weights cannot be absorbed by powers of q. To realign, the higher-index word would have to spend two and the lower-index word one; factoring out the common lowest weight would require q^j=q^k+2q^l. The right side has leading residue 2 at its negative 3-adic valuation, including when k=l after reducing 3q^k; the left has leading residue 1. This excludes the proposed realignment. No word has a second extra zero. So the mixed block is the last returning one; the remaining zero is at level zero for the one-zero role, while the two-zero role has no remaining zero. The earlier b−2 shared levels are distinct and higher than l, and l≥2. Exactly binomial(a−1,b−1) such pairs occur (sum over l); three distinct words cannot have this many returning blocks because there are only two roles.

The k-subset moments are Σ_j binomial(j,k) F_j(a). For k≥3 their degree is at most b−2, and the pair moment has the leading coefficient above. Invert the finite triangular system, using the bound on class size. This yields the claimed degrees and leading coefficient.

## Damage cannot wrap across the marked prefix

When two offsets differ by an integer 0<c≤2^b−2, their inverse sources with common terminal value differ by c (order them to be x and x+c). Let n=a+b. The alignment of their residues modulo 2^n cannot wrap: if it did, the same two prefix residues could be represented by ordinary integers −u and v with u≥1, v≥0, u+v=c. These representatives would have the given parity prefixes and would reach the very same terminal value by the affine law. The shortcut map preserves the negative and nonnegative sets separately, a contradiction. Thus everything at bit n and above agrees for **every** suffix.

If bit j≥b disagrees with j<n, crossing its boundary similarly puts the larger source congruent mod 2^j to some v between 0 and 2^b−3. The positive/nonnegative integer v has at most b zeros among its first j steps. Each odd run from a nonnegative value is finite: in z=x+1 it uses at most log_2 z steps, multiplying z by 3/2 per step. A zero thereafter does not increase z. Starting at z<2^b and advancing through at most b+1 odd runs, the number of steps before the (b+1)st zero is at most b+b Σ_(i=0)^b (log_2 3)^i. The largest possible changed index is consequently bounded in terms of b alone. Scanning the finite small representatives improves this general bound for each b.

For b=4 the small representatives give a window of 11 bits. All higher-level states that feed these low bits are already represented by a=45: there are at most 35 non-loop high steps for a pair, and one can pad with initial zero-carry loops. Within the retained low window only terms with j≤10 matter modulo 2^11. Thus the replay checking 211,876 words at a=45 rules out every collision beyond bit 2 **for all** a, not just for that sample. Bit 2 is attained. The independent moment calculation gives, for a≥2, binomial(a+1,3)−a+3 doubletons, binomial(a+1,2)−1 tripletons, and a−1 quadrupletons, with no higher classes.

## Replays

```js
function moments(b,k,N){
 let states=new Map([[Array(k).fill(b).concat(Array(k-1).fill(0),0).join(),[Array(k).fill(b),Array(k-1).fill(0),0,1n]]]);
 const out=[], all=(1<<(k-1))-1, seen=new Set();
 for(let a=0;a<=N;a++){
  let total=0n;for(const [R,U,F,w] of states.values())if(F===all)total+=w;out.push(total);
  if(a===N)break;
  const next=new Map();
  for(const [R,U,F,w] of states.values()){
   const D=Array(k), Q=Array(k), V=Array(k-1);
   function gen(i,f,base){
    if(i===k){
     const key=Q.concat(V,f).join(),old=next.get(key);
     if(old)old[3]+=w;else next.set(key,[[...Q],[...V],f,w]);seen.add(key);return;
    }
    for(let t=0;t<=R[i];t++){
     if(i&&!(f>>(i-1)&1)&&D[i-1]>t)continue;
     D[i]=t;Q[i]=R[i]-t;const c=(1<<R[i])-(1<<Q[i]);
     if(!i)gen(i+1,f,c);
     else {const u=U[i-1]+c-base;if(u%3)continue;V[i-1]=2*u/3;gen(i+1,f|((t>D[i-1]?1:0)<<(i-1)),base);}
    }
   }
   gen(0,F,0);
  }states=next;
 }
 return [out,seen.size];
}
function num(b,k){
 const B=k*b+(k*b+1)*Math.floor(Math.log(2*((1<<b)-1))/Math.log(3)) + b;
 const [a,sz]=moments(b,k,B), z=[];
 const choose=(n,j)=>{let x=1n;for(let i=1;i<=j;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
 for(let j=0;j<a.length;j++){let p=0n;for(let i=0;i<=b&&i<=j;i++)p+=BigInt(i%2?-1:1)*choose(b,i)*a[j-i];if(p)z.push([j,String(p)]);}
 return {b,k,states:sz,num:z,values:a.slice(0,10).map(String)};
}
function damageFour(){
const survive=(v,b)=>{let n=0,c=0;for(;;){if(v%2n===0n){if(c===b)return n;c++;v/=2n;}else v=(3n*v+1n)/2n;n++;}};
const horizon=Math.max(...Array.from({length:14},(_,i)=>survive(BigInt(i),4)))+1;
if(horizon!==11)throw Error("header bound");
const bound=8+9*3,a=horizon-1+bound, M=3n**BigInt(a), L=1n<<BigInt(horizon);
let inv=1n;for(let i=0;i<8;i++)inv=BigInt.asUintN(horizon,inv*(2n-M*inv));
const powers=Array.from({length:a+1},(_,i)=>2n**BigInt(i)*3n**BigInt(a-i));
const map=new Map();let words=0,pairs=0,largest=0;
function gen(j,i,S){if(i===4){const k=S%M, code=(-S*inv-1n)&(L-1n),L0=map.get(k)??[];for(const q of L0){const x=q^code;if(!x)throw Error("duplicate");largest=Math.max(largest,x.toString(2).length);pairs++;}L0.push(code);map.set(k,L0);words++;return;}for(let z=j;z<=a;z++)gen(z,i+1,S+(1n<<BigInt(i))*powers[z]);}
gen(0,0,0n);if(largest!==3)throw Error("not confined");return {a,horizon,words,pairs,largest};
}

console.log([num(2,2),num(3,2),num(3,3),num(4,2),num(4,3),num(4,4),num(4,5)]);
console.log(damageFour());
```
