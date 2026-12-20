# Cap four with both end gaps and the multiset fixed

[Weil's cap-four construction](https://github.com/eliottcassidy2000/math/blob/ff6981d3de741db6e44f40286f84834d71ffc193/research/weil-gilbreath-cap-four-universal-euler-hot-lift.md) makes a synthetic hot/cold pair keeping a full Euler tape, by changing the first gap. [Lagrange's cap-31 swap](https://github.com/eliottcassidy2000/math/blob/60209c7e9e4ef7bdab111ad6c3efeb50aa2e3f85/research/lagrange-gilbreath-euler-cap31-wheel-and-endpoint-swap.md) also keeps both endpoints and a wheel. Here the sharp cap-four threshold still survives holding the **two end gaps, the total span, the entire gap multiset, and the ordered Euler labels** fixed. It uses an adjacent swap of 1 and 3. This does not additionally keep the mod-60 wheel.

Use the [first genuine full Euler parity shadow](https://github.com/eliottcassidy2000/math/blob/1647802ec6de000a417b488bc5701cd64509b08b/research/littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md), the forty consecutive primes starting 75,340,487 and ending 75,341,221. Replace odd half-gaps by 1 and even half-gaps by 4. On that fixed base:
- Change position 4 from 1 to 3 (positions start at zero): the triangle never cools, and its final four rows are [0,0,0,2], [0,0,2], [0,2], [2].
- Instead change position 5 from 1 to 3: it first cools at depth 33 and ends at 0.

The two tapes differ by swapping 3 and 1 at positions 4 and 5. Both have the same positive cap four, the same end half-gaps 1 and 4, half-span 89, identical gap multiset, and the same 32 ordered distinct labels. One cannot make a smaller nontrivial parity-preserving multiset edit than swapping two sites separated in value by two. Cap three cannot do this for a full Euler shadow by [Erdős's cap-three theorem](https://github.com/eliottcassidy2000/math/blob/2e906401a071e40b20efa82dc1cf4051a2b96ff0/research/erdos-gilbreath-cap-three-alternating-run-cooling.md). The prime sequence supplies only the parity and labels; both edited tapes are synthetic.

## An exact two-track cellular automaton

All values after the first row of differences are between zero and three. For such a cell a keep p=a mod 2 and h=1[3 does not divide a]. Then (p,h)=(0,0),(1,0),(0,1),(1,1) represent 0,3,2,1 respectively. For the two parents L,R, the child satisfies

    p′ = p_L XOR p_R,
    h′ = h_L XOR h_R XOR (h_L h_R p′).

Indeed if precisely one parent is divisible by three then the child is not; if both are divisible by three then the child is; and when both are nonzero modulo three their values are in {1,2}, so their difference is 1 exactly when their parities differ. This keeps the named heat bit and is lossless, unlike Rule 90 on p alone.

For the original positive cap-four row write f_i for the flip 1→3 or 4→2 from the canonical residue lift. In the first difference row the heat bit is f_L XOR f_R if the two original gap parities are equal, and f_L OR f_R if the original gap parities are different, by the four-value lookup. In particular after changing only the second gap, the first heat row begins with [1,1] and all remaining heat bits vanish. The second column stays hot, so the first column is set to 1 whenever the next left Pascal-boundary bit is 1 and toggles otherwise. The apex is hot modulo three iff its trailing run of zero bits among those boundary reads has even length. This is an exact marked near-boundary test rather than a mere tally of odd gaps.

For a second exact first-hit test, fix the suffix but allow the first gap either positive value of its given parity under cap four. Before the two possible left-boundary values merge they are two apart. Let c be their midpoint and b the unchanged right neighbor at that step. The next possibilities merge iff b=c; otherwise their next midpoint is |c−b| and they remain two apart. Thus survival of the endpoint bit is exactly non-hitting of zero in the midpoint fold driven by that same suffix. These are controlled finite statements.

## Replay

~~~js
function prime(n){if(n<3||!(n&1))return n===2;for(let d=3;d*d<=n;d+=2)if(!(n%d))return false;return true;}
const P=[];for(let p=75340487;P.length<40;p+=2)if(prime(p))P.push(p);
const x=P.map(p=>(p>>1)&1),labels=[];
for(let i=0;i<32;i++){
 let v=x[i]^x[i+8];
 for(let r=1;r<=4;r++){let m=8-r,b=0;for(let j=m;;j=(j-1)&m){b^=x[i+(r+j===8?0:r+j)];if(j===0)break;}v|=b<<r;}
 labels.push(v);
}
if(P.at(-1)!==75341221||new Set(labels).size!==32)throw Error("prime witness");
const g=P.slice(1).map((p,i)=>((p-P[i])/2)&1?1:4);
const classify=i=>{
  let w=g.slice(),first=-1,apex;w[i]=3;
  if(w.reduce((a,b)=>a+b,0)!==89||w[0]!==1||w.at(-1)!==4)throw Error("span");
  for(let d=0;w.length;d++){
    if(first<0&&w.every(x=>x<=1))first=d;
    apex=w[0];w=w.slice(1).map((x,j)=>Math.abs(x-w[j]));
  }
  return [first,apex];
};
if(classify(4).join()!=="-1,2"||classify(5).join()!=="33,0")throw Error("fold");
~~~
