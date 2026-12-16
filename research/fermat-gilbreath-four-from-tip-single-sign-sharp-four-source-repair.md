# Four steps from the tip, one negative boundary sign restores full control

The [midpoint negative reference](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md) gives full even-interior control, while the [penultimate negative reference](https://github.com/eliottcassidy2000/math/blob/eb670e5567f0fd0e2d381217fc952bcc490b0f28/research/ramanujan-gilbreath-penultimate-sign-two-parity-blocks.md) retains a parity split. Put the only negative gate instead at (P−4,0), for P=2^d≥8. Then:

- All even masks on the interior 1,…,P−2 are reachable.
- Given the entire two-source menu, **exactly d−1 more gates** are necessary and sufficient, and all may be four-source gates at height 3.
- The full span first occurs at edit height P/4 for P≥16, and at height 3 for P=8.

The sign position and the height of the *edited* gates are different budgets. These are fixed signed-transport statements.

## Two-source components

Write an interior address as 4s+ℓ, with ℓ in {0,1,2,3}, and put m=d−2. In the [activation rule](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md), a gate (u,i) with even unsigned downstream count has mask z^i(1+z)^u, active if the unsigned count divided by two is odd, XOR the test i⊆P−4−u. The latter is a binary-submask test, false if u≥P−4.

The two-source gates have u=2^b. At b≥2, a possible invisible gate has bit b of i equal to one, while P−4−u has it zero. These gates are therefore unchanged from the positive adjacent swaps. They connect the high bits s within each Hamming slice at fixed ℓ. At height 1, bit 1 of i must differ from bit 2; the low three-bit transitions are 3↔4 and 5↔6. At height 2, bit 2 is zero and bit 0 is one; the low transition is 3↔5. This follows directly by taking the one-carry test XOR the submask test.

Consequently the two-source graph has two isolated vertices 1 and 2 and m connected components C_k, 1≤k≤m, where C_k comprises ℓ=0,1,2 addresses of high weight k and ℓ=3 addresses of high weight k−1. The low transitions join each of the four constituent high slices: setting the low bit of s as required is possible throughout the indicated nonempty ranges. There is no edge between distinct C_k. The endpoints 0,P−1 are never used.

## Four-source gates give exactly the missing chain

Contract each two-source component to one parity register. Gate (3,1) is active and reduces to the pair {1,2}: its other two addresses both belong to C_1. For each k=0,…,m−1 choose an even s of Hamming weight k (for instance s=2(2^k−1)). Gate (3,4s+2) is active: in the unsigned row P−4 exactly one carry starts at bit 1 and stops at bit 2, and the negative reference cannot flip its activation because bit 1 of P−7 is zero. Its four addresses reduce to the pair C_k,C_(k+1), with C_0 here meaning vertex 2. Indeed the last two addresses have the same high register and cancel. This makes a chain from vertex 1 through vertex 2 and all m components. The component-even subspace requires m+1 independent joins, each new gate adds at most one vector, and the displayed m+1=d−1 attain the bound. By simultaneous invisibility the linear span is the actual reachable set for the frozen reference.

## Why the height P/4 is necessary

The construction uses no gate above max(3,P/4). To show optimality for P≥16, write H=P/2 and suppose u<P/4. Only a gate whose support crosses H can alter the parity of the upper half. Write its start i=H−x, 1≤x≤u. The parity in the upper half is odd exactly when x−1 is a submask of u−1: the partial sums of Pascal coefficients are the coefficients of (1+z)^(u−1) in characteristic two. Put t=x−1 and r=u−1−t. The two complementary arguments of its downstream binomial are H−1−t and H−1−r. Because t and r have disjoint bits, the sum of their complements begins carrying at the first zero bit of u−1 and continues up through the P/4 bit. Since u<P/4, there are at least two carries. The gate is inactive on the positive reference. Nor does the sign switch it on: the switch requires i disjoint from u+3 within the H-bit span, equivalently u+3⊆t, impossible because t≤u−1. Here u+3<H holds for P≥16. Thus upper-half parity remains an extra invariant below P/4. At P=8 the height-1 and height-2 moves are all two-source, so the component count gives the depth-3 lower bound.

This later negative mark has a different two-source quotient from the midpoint and penultimate marks. It does not claim the reference or an edit is realized by actual consecutive prime gaps, or prove a prime-anchored Gilbreath statement.

```js
function test(P){
 const C=Array.from({length:P},()=>new Uint8Array(P));for(let n=0;n<P;n++){C[n][0]=1;for(let j=1;j<=n;j++)C[n][j]=(C[n-1][j-1]+C[n-1][j])&3;}
 const B=Array(P).fill(0n);let dim=0,depth=0,two=0,V=P-4;
 function insert(z){while(z){const i=z.toString(2).length-1;if(B[i])z^=B[i];else{B[i]=z;dim++;return;}}}
 function mask(u,i){if(i<=0||i>=P-1-u||C[P-1-u][i]&1)return 0n;
  const on=(C[P-1-u][i]>>1)^+(u<V&&(i&~(V-u))===0);
  if(!on)return 0n;let z=0n;for(let s=u;;s=(s-1)&u){z|=1n<<BigInt(i+s);if(!s)break;}return z;
 }
 for(let u=1;u<P;u*=2)for(let i=1;i<P-1-u;i++)insert(mask(u,i));
 const d=Math.log2(P),m=d-2;
 if(dim!==P-2-(m+2))throw Error("two-source rank");
 insert(mask(3,1));
 for(let k=0;k<m;k++)insert(mask(3,4*((1<<k)-1)*2+2));
 if(dim!==P-3)throw Error("four-source repair");
 B.fill(0n);dim=0;
 for(let u=1;u<P;u++)for(let i=1;i<P-1-u;i++){
  insert(mask(u,i));if(dim===P-3&&!depth)depth=u;
 }
 if(depth!==(P===8?3:P/4))throw Error("sharp depth");
}
for(let P=8;P<=256;P*=2)test(P);
```
