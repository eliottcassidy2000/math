# The fresh hinge pays exactly one extra read through three erasures

For one known separation of the actual mod-25 hinge, treat the common scalar as unknown, allow each phase/covector pair only once on a branch, and verify the reference under one wrong reply and z visible erasures. For **z=0,1,2,3**, the exact adaptive budget is **6+z**. The [repeated-read optimum](https://github.com/eliottcassidy2000/math/blob/a166a85e6313ddb08b0be01e3f8be810d7ebf3e3/research/project11_hinge_adaptive_faults_and_universal_phase_budget.md) is 5+z. The [fresh fixed-distance theorem](https://github.com/eliottcassidy2000/math/blob/650d065ab2460c847c0387fed5057b83f3b1a93f/research/project11-hinge-fixed-fresh-all-distances.md) gives fixed costs 7,8,11,12 for those four erasure loads. Thus the one-read freshness penalty in the adaptive game does not grow across the first three erasures, despite the larger jumps in the fixed schedule.

The lower bound follows by erasing the first z answers: the rest is a fresh one-lie tree on a subset of the menu, and [six are necessary with no erasures](https://github.com/eliottcassidy2000/math/blob/bbe5631c20988bb9aec9c8c0d31cf272f45a5cc2/research/project11_hinge_fresh_one_lie_requires_six.md), without a supplied shared scalar. For the upper bound the finite minimax replay below checks an explicit full tree by exact recursion.

## Which physical menu is being priced

Take the [verified common affine normal form of all four named separations](https://github.com/eliottcassidy2000/math/blob/main/research/project11_frobenius_hinge_nonsplit_affine_symmetry.md): the five reference lines in the shared plane z=0 are y=0, x−y=0, x+y=0, x−2y=1, x+2y=1. Let their centered left sides be L_j. A legal fresh numerical covector in phase j, up to nonzero scale, is L_j+λz for λ∈F₅ or z itself. Each is distinct **within that phase**; the pure normal can be queried once at each of the five physical phases. Thus the coherent alternatives are the 125 triples (x,y,z) in F₅³, and the reference is the separate all-zero word. Common translation and scaling of the individual reported equations preserve equality, errors and erasures; the normal-form equivalence is used only for each supplied named separation separately. This is not an observer that freezes the same numerical covectors across different unknown separations.

The recursion retains alternative bitsets A,B that have used zero or one errors and follows every answer or permitted erasure. A candidate pair of opposite verdicts with enough total remaining corruptions can give a common continuation by splitting replies, which yields the only distance-based pruning test. Pure-normal slots at unused phases have identical full response rows; considering one representative at each node is safe, since consuming either removes exactly one identical copy and changes no other query's freshness. The construction chooses different fifth and sixth reports on different outcome branches; it is not just the fixed seven-query bank truncated by an erasure.

## Replay
```js
const F=(1n<<126n)-1n,N=F^1n,Q=[];
for(let p=0;p<5;p++)for(let l=0;l<6;l++){
 const B=[1n,0n,0n,0n,0n];
 for(let x=0;x<5;x++)for(let y=0;y<5;y++)for(let z=0;z<5;z++){
  const v=l===5?z:(([y,x-y,x+y,x-2*y-1,x+2*y-1][p]+l*z)%5+5)%5;
  B[v]|=1n<<BigInt(1+x+5*y+25*z);
 }
 Q.push(B);
}
const cache=new Map,full=2**30-1;
const pc=m=>{let n=0;for(;m;m&=m-1)n++;return n;};
function ok(A,B,z,k,M){
 const S=A|B;if(!(S&1n)||!(S&N))return true;
 k=Math.min(k,pc(M));
 if(k<=z+ +(!!(A&1n))+ +(!!(A&N)))return false;
 const key=[A,B,z,k,M].join();if(cache.has(key))return cache.get(key);
 let seenNormal=false;
 for(let j=0;j<30;j++)if(M>>j&1){
  if(j%6===5){if(seenNormal)continue;seenNormal=true;}
  const R=M^(1<<j);
  if(z&&!ok(A,B,z-1,k-1,R))continue;
  if(Q[j].every(f=>ok(A&f,(B&f)|(A&(F^f)),z,k-1,R))){
    cache.set(key,true);return true;
  }
 }
 cache.set(key,false);return false;
}
for(let z=0;z<=3;z++)if(!ok(F,0n,z,6+z,full))throw Error(z);
```
The recurrence elects its next query by the smallest working row index, so it also specifies a concrete deterministic policy without shipping a large explicit tree. No result for four or more erased replies is asserted here. Compare [binary fresh center selection](https://github.com/eliottcassidy2000/math/blob/6a53eaafbe1cff5282ea1906eddfb9d46c0fb10b/research/gilbreath-projective-small-rank-three-fourth-boundary-replay.cjs), [shifted root parity classes](https://github.com/eliottcassidy2000/math/blob/c6f1d4e8a5f58c9110d021f3dab2516f503c5992/research/project03-active-root-exact-integral-loss-and-two-phase-faults.md), and the [fresh pinned rim](https://github.com/eliottcassidy2000/math/blob/484070f37c046728a9558c372d8e03583199016e/research/project11-pinned-27-links-194-fresh-zero-test.md): each has to track query identities separately from the numerical reply they represent.
