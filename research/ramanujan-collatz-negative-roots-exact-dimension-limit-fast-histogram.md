# Exact dimension as a cylinder-growth limit for low-cost inverse roots

The [15-inversion Cantor construction](https://github.com/eliottcassidy2000/math/blob/ef315cb4e6246da6c834d0dc914dacb730d06b46/research/collatz-negative-shadow-dense-cantor-lower-dimension.md) gives dimension at least 0.88429 for height-neutral-cost ternary roots. A single doubling sweep per level improves the strict numerical lower bound to **0.8918** using 18 inversions. More importantly, cylinder growth gives an exact variational characterization of the dimension, with no gap between liminf and limsup exceptional sets. Neither result decides the specified integer root 2.

## Exact limit formula

For a ternary unit N let L_h(N) be the least total delay for h odd inverse packets N↦(2^a N+1)/3, a≥1. The terminal state is unrestricted. Let B_h(α) count residue balls mod 3^h on which L_h≤αh, and define f(α)=lim_h log B_h(α)/(h log 3). For α≥1 there is at least an all-ones word, so this is defined.

Each inverse word of h packets is read backwards as an injective affine similarity g of ratio 3^(-h) whose image of Z_3 is its entire starting ball. For each counted ball choose one witness word. Composing a chosen h-word with a chosen k-word gives a legal (h+k)-word at cost at most α(h+k). Distinct pairs give disjoint balls: if the first words differ their images are disjoint, and otherwise the common first similarity is injective. Thus B_(h+k)(α)≥B_h(α)B_k(α), and Fekete's lemma gives the limit as the supremum over h.

For either sublevel set

    E_inf(α) = {N : liminf_h L_h(N)/h ≤ α},
    E_sup(α) = {N : limsup_h L_h(N)/h ≤ α}

the Hausdorff dimension is exactly f(α). For the lower bound, repeatedly concatenate the B_h(α) chosen h-words, keeping their starting balls disjoint. Equal-scale cylinder counting gives dimension log B_h/(h log 3) and every root in this set has limsup cost ≤α because the possible intermediate offsets and costs within an h-word are bounded. For the upper bound, cover the liminf set by the limsup of the balls counted at α+ε, then send ε to zero. Right continuity is not assumed: prepend r copies of delay one to each h-word, where r is the ceiling of εh/(α−1). This costs r and proves B_(h+r)(α)≥B_h(α+ε) for α>1. The limit yields f(α+ε)≤(1+ε/(α−1))f(α). At α=1 the elementary bound B_h(1+ε)≤binom(floor((1+ε)h),h) gives dimension zero as ε tends down to zero. Thus finite weighted block constructions can approximate the exact dimension through the cylinder-growth limit, not just produce isolated examples.

## Fast exact histogram

The prior recurrence tried every legal first delay for each residue. On units mod M=3^h, splitting the first shortcut instead gives

    c_h(n) = 1 + min(c_h(2n), c_(h−1)((2n+1)/3) if n=1 mod 3).

All arguments on the right are read at their respective moduli. The first term takes at least one even inverse before the next odd inverse; the second uses an odd inverse immediately. Multiplication by 2 is a single cycle on the units mod M; its full order is 2*3^(h−1) by lifting 2²−1=3. Sweep backwards around it and cache the previous entry as c_h(2n). At each unit, either the smallest parity-compatible delay or the delay two higher leaves a unit, so the total cost is at most 4h. A 4h warm-up makes the circular recurrence exact with no full second pass. Runtime per level is linear in 3^h, and only two adjacent byte arrays are needed. The replay agrees with every bin in the older 15-inversion histogram.

For h=17 there are 86,093,442 unit balls. With J=21, weights A^j B^(J−j) for cost 17+j and (A,B)=(1961,4000), let Z be the sum of all weights and T their cost-weighted sum. The exact integer replay bounds T/Z strictly between 26.9442 and 26.9443, below 17 log2 3, and gives

    [log Z − J log B + (T/Z−17) log(B/A)] / (17 log 3) > 0.8895.

To see this dimension as a concrete bound, take huge superblocks that use every ball the same fixed multiple of its integer type weight. Every arrangement is disjoint and has the same strict mean cost bound, and the logarithm of the multinomial count per digit tends to the displayed expression. This is the equal-contraction, disjoint-cylinder specialization of [Hutchinson's self-similar dimension principle](https://maths-people.anu.edu.au/~john/Assets/Research%20Papers/fractals_self-similarity.pdf), or follows directly by the uniform measure on arrangement cylinders.

At h=18 the same sweep counts 258,280,326 balls. Stream the final histogram without storing its row. With J=22 and (A,B)=(3051,6250), the mean lies strictly between 28.5292 and 28.5293, below 18 log2 3. Exact integer comparisons as above give dimension > 0.8918 (the type entropy is approximately 0.8918386).

## Reproduce

```js
function hist(H){
 let row=new Uint8Array([0]),M=1;
 for(let h=1;h<=H;h++){M*=3; const next=new Uint8Array(M);next.fill(255);
 let n=1;
 for(let i=0;i<=4*h;i++)n=(2*n)%M;
 let u=254, count=Array(4*h+1).fill(0);
 for(let i=-4*h;i<2*M/3;i++){
  n=n%2?(n+M)/2:n/2;
  const k=2*n+1;let a=254;if(k%3===0)a=row[(k>=M?k-M:k)/3];
  u=1+Math.min(u,a);if(i>=0){if(u>4*h||n%3===0)throw Error("bound");next[n]=u;count[u]++}
 }
 row=next;
 if(h>=12){if(h===H)return count}
 }
}
const c=hist(17), h=17, J=21, A=1961n, B=4000n;
const expected=[1,17,136,816,3861,15298,52495,159658,435846,1074304,2389658,4761849,8361208,12600781,15760908,15836171,12514977,7687179,3441078,909538,86553,1110];
if(c.slice(17,39).join()!==expected.join() || c.reduce((x,y)=>x+y)!==86093442) throw Error("histogram");
let Z=0n,T=0n;
for(let j=0;j<=J;j++){
 const w=BigInt(c[h+j])*A**BigInt(j)*B**BigInt(J-j);
 Z+=w; T+=BigInt(h+j)*w;
}
if(!(269442n*Z<10000n*T && 10000n*T<269443n*Z && 2n**269443n<3n**170000n)) throw Error("mean");
if(!(Z**10000n*B**99442n > 3n**151215n*B**210000n*A**99442n))throw Error("dimension");
```

## Stream the last level at depth 18

```js
function hist(H){
 let row=new Uint8Array([0]),M=1;
 for(let h=1;h<=H;h++){M*=3; const next=h===H?null:new Uint8Array(M);if(next)next.fill(255);
 let n=1;
 for(let i=0;i<=4*h;i++)n=(2*n)%M;
 let u=254, count=Array(4*h+1).fill(0);
 for(let i=-4*h;i<2*M/3;i++){
  n=n%2?(n+M)/2:n/2;
  const k=2*n+1;let a=254;if(k%3===0)a=row[(k>=M?k-M:k)/3];
  u=1+Math.min(u,a);if(i>=0){if(u>4*h||n%3===0)throw Error("bound");if(next)next[n]=u;count[u]++}
 }
 row=next;
 if(h===H){return count}
 }
}
const c=hist(18),h=18,J=22,A=3051n,B=6250n;
if(c.slice(18,41).join()!=="1,18,153,969,4829,20121,72569,232038,667057,1737746,4111312,8803188,16876195,28394706,40747646,48183173,45547272,33815398,19379853,7835026,1732506,117780,770" || c.reduce((a,b)=>a+b)!==258280326)throw Error("histogram");
let Z=0n,T=0n;
for(let j=0;j<=J;j++){const w=BigInt(c[h+j])*A**BigInt(j)*B**BigInt(J-j);Z+=w;T+=BigInt(h+j)*w;}
if(!(285292n*Z<10000n*T && 10000n*T<285293n*Z && 2n**285293n<3n**180000n))throw Error("mean");
if(!(Z**10000n*B**105292n>3n**160524n*B**220000n*A**105292n))throw Error("dimension");
```
