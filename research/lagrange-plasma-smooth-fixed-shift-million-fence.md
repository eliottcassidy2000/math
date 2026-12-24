# Smooth exponent pairs: exact one-million shift fence

Extends [the first split and three-term progression exclusion](https://github.com/eliottcassidy2000/math/blob/1ff69b4835f37b69cb6363a00b4ec935dff4ae26/research/lagrange-plasma-smooth-exponent-progression-exclusion.md) and [the pre-integer no-join theorem](https://github.com/eliottcassidy2000/math/blob/61b4a19e096c405d1d6dfefb43e9b7b61470739c/research/lagrange-plasma-smooth-macro-preinteger-no-join.md). We ask for simultaneous finite survival of starts 9^(−M),9^(−M−h), not equality of their actual orbit sites.

**Results.** Every 1<=h<=1,000,000 loses joint survival by depth 20. Only h=69,248 reaches depth 19, with four exponent classes. The depth-18 shifts are exactly 69,248,243,338,404,304,568,998. Shift 6 lasts exactly three blocks and shift 10 exactly five, answering the small-shift handoff. Across all shifts, the set compatible at every depth in Z₂ has upper dimension at most 2/3 and measure zero, because the length-L admissible difference residues are at most |E_L|²=4^(L−1) in modulus 8^(L−1). This sparse-set bound does not exclude a specific nonzero integer shift outside the fence.

## Exact intercept continuation
Put A=9^h and X=AY+D. Both initial words begin 101, giving D_1=7(1−A)/8. Since A≡1 mod8, D modulo 8 allows pairs of intercepts:
- 0: (5,5) or (7,7)
- 2: (5,7)
- 6: (7,5)
- otherwise no pair.
Each changes D to (9D+c_X−A c_Y)/8. A fixed allowed first branch and any continuation have exactly one M class in the length-L clock: for Y=9^(−M−h) the single Y-word fixes one class, and the intercept phase ensures X's word agrees. Thus next states may merge only in the observer; retain their multiplicities.

## Exhaustion and replay
Generate E_L by lifting each residue modulo 8^(L−2) by its next base-8 digit, then checking 9^(−M) using modular exponentiation and literal macro recurrence. For L=8,...,18, the counts of positive h<=10^6 in its modular difference set are:
    3434, 1734, 835, 440, 232, 119, 55, 33, 18, 10, 4.
At L18 the modulus exceeds the shift bound; use cyclic near-neighbors in the sorted E18 list. The four survivors separately replay under the intercept rule, giving depth-19 counts 4,0,0,0 in the above sorted order, then zero.

```js
const H=1000000n;
function pow(a,b,m){let x=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)x=x*a%m;return x}
let E=[0n],P=1n;
for(let L=2;L<=18;L++){
 const Q=64n*P;let j=1n;while((j*Q+1n)%9n)j++;const g=(j*Q+1n)/9n;
 let F=[];for(let r of E)for(let s=0n;s<8n;s++){
  let M=r+s*P,x=pow(g,M,Q),i=0;
  for(;i<L;i++){let u=x&7n;if(u!==1n&&u!==3n)break;x=(9n*x+(u===1n?7n:5n))/8n;}
  if(i===L)F.push(M);
 }E=F;P*=8n;
}
E.sort((a,b)=>a<b?-1:1);
let S=new Set(),n=E.length;
for(let i=0;i<n;i++)for(let j=i+1;j<i+n;j++){
 let d=E[j%n]+(j>=n?P:0n)-E[i];if(d>H)break;if(d>0n)S.add(String(d))
}
if([...S].sort().join()!==["69248","243338","404304","568998"].sort().join())throw Error("fence");
function test(h){
 let A=9n**BigInt(h),D=[7n*(1n-A)/8n],L=1;
 while(D.length&&L<=20){let F=[];for(let d of D){
 let t=d&7n;let B=t===0n?[[5n,5n],[7n,7n]]:t===2n?[[5n,7n]]:t===6n?[[7n,5n]]:[];
 for(let [x,y] of B)F.push((9n*d+x-A*y)/8n);
 }D=F;L++;if(!D.length)return L-1;
 }throw Error("unresolved");
}
for(let [h,L] of [[6,3],[10,5],[69248,19],[243338,18],[404304,18],[568998,18]])if(test(h)!==L)throw Error("tail");
```

## Random reading and archive connections
- [Plasma odd first visits, lines 1–50](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/odd_first_visits.tex#L1-L50) weights named starts at a fixed first visit by a multiplicative path mark. Our cylinder count charges word multiplicities only; it neither estimates visitor mass nor supplies a renewal law.
- [S173 composite shift masks](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session173_modular_clocks_20261103/runner/result.md): local shift-tree overlaps must be tracked before counting forbidden shifts, although the runner margin does not transfer.
- [S171 winding codes](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session171_knots_information_20261103/winding_codes/NOTE.md): a quotient return is not literal source equality. Here paired parity survival and a common site are different propositions.
- [S172 future-observer metric](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session172_memory_dynamics_20261103/observers/NOTE.md): retain the actual prefix cylinder to bound observer memory, not arithmetic height. The present finite fence does not give a single-start stopping bound.
