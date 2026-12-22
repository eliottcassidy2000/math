# Fair inverse-stack mixing: exact affine classification and a nonlinear one-step saving

Extends [Gauss's 2k-step Rule 30 mixing theorem](https://github.com/eliottcassidy2000/math/blob/684c144f9db6b21a92e1b54d4f87966d7158049e/research/gauss-rule30-inverse-reset-language-and-linear-mixing.md). Time here is exact distributional mixing under fair raw input, not resetting all initial states with one deterministic common word.

Write a left-permutive elementary rule as x XOR f(y,z), and encode f with bit index 2y+z. At inverse depth k the top output is iid fair after any initial state by permutivity. The state is the rightmost pair of each row of the triangular consecutive-history map
F(x)_i = x_(i+2) XOR f(x_(i+1), x_i),
starting with the last 2k top bits in chronological order and successively shortening by two. Thus 2k steps always suffice. At a smaller time t the distribution is the pushforward with the oldest 2k−t top bits fixed and the rest independently fair.

## Exact affine answer

For f(y,z)=c XOR a y XOR b z, the exact time is:
- 2 if a=b=0;
- k+1 if a=1,b=0;
- 2k if b=1.

When b=1, the oldest bit in each row is determined from that row's two newest bits and its shorter image by backward substitution; the full history map is bijective onto 4^k states. Equivalently the two observed bits in successive rows introduce two oldest fresh coordinates with a triangular coefficient-one condition. When b=0,a=1 the dependency grows by only one step per row, and the earlier of the two observed bits at depth l has coefficient one on the (l+2)-th newest top bit. Hence the k+1 relevant bits are recovered, and no older bit is used. When a=b=0 only the latest two bits are used and the top pair reveals both. In every case the law is uniform on 2^t states for the stated time t, impossible from fewer than t fair letters.

## Four nonlinear rules with a sharp witness

For masks 2,4,7,14 (Wolfram 210,180,135,30), there is a bit u with f(u,u)=0 and for which f(u,z) is permutive in z. The all-u stack consequently has exactly one top history: descend by induction on the known shorter all-u row, then invert one old coordinate at a time with its two younger bits equal to u. Its stationary mass 2^(-2k) proves exact 2k mixing.

## Rules 75 and 45 save an entire step

Mask 11 (rule 75) has f(y,z)=1 XOR y XOR yz, so f(0,z)=1 and f(1,z)=z. For k≥3 the law after 2k−1 steps is independent of the sole missing oldest bit x_0. Fix the other bits and switch x_0 as follows:
1. If x_1=0, switch x_0 alone, leaving F(x) unchanged.
2. If x_1=x_3=1, switch x_0 alone. Only F(x)_0 changes, and F(x)_1=0 shields F²(x) because f(0,z)=1. The changed bit in F(x) is not read by the rightmost pair.
3. If x_1=1 and x_3=0, switch x_0 and x_2 together. F(x)_0 is unchanged because it is x_2 XOR x_0. F(x)_1 is unchanged because f(x_2,1)=1. F(x)_2 is unchanged because f(0,x_2)=1. All other lower coordinates are unchanged.

The top rightmost pair is never touched for k≥3, so this is a measure-preserving bijection between the two oldest-prefix fibers with identical physical outputs. Complementing all bits conjugates masks 11 and 13 (rule 45); fair input is invariant under the corresponding alphabet relabeling. This proves an all-depth upper bound of 2k−1. For both masks finite full-history histograms at k=3,…,9 exhibit an atom of mass (2 mod 4)/2^(2k), proving that 2k−1 is exact at those depths. The all-depth matching lower bound and a classification for masks 1 and 8 remain open here. At k=1,2 all four of these exceptional masks have exact 2k mixing by direct enumeration.

## Finite denominator check (JavaScript)

```js
function state(x,k,f) {
  let s=0;
  for (let l=0;l<k;l++) {
    const n=2*(k-l);
    s|=(x>>(n-2)&3)<<(2*l);
    let y=0;
    for (let i=0;i<n-2;i++)
      y|=((x>>(i+2)&1)^(f>>((x>>(i+1)&1)*2+(x>>i&1))&1))<<i;
    x=y;
  }
  return s;
}
for (let k=1;k<=9;k++) for (const f of [1,8,11,13]) {
  const N=1<<(2*k), c=new Uint32Array(N);
  for (let x=0;x<N;x++) c[state(x,k,f)]++;
  if (k<=2 && !c.some(a=>a%2)) throw Error("expected odd atom");
  if (k>=3 && [11,13].includes(f) &&
      (c.some(a=>a%2)||!c.some(a=>a%4===2))) throw Error("one-bit saving");
}
```
