# Mixed signs reduce the exact four-moment threshold from 25 to 19

Let P_j=Σ ε_i x_i^j for j=1,…,4 with x_i∈Z₂ and fixed ε_i∈{±1}. A target is admissible when its four labels below occur on some unsigned tape (equivalently any signed tape of unrestricted size). **Every fixed mixed sign pattern of length at least 19 realizes every admissible exact target.** Nineteen is sharp uniformly over sign patterns: seventeen plus signs and one minus sign miss an admissible label already at low precision. The sufficient width has a finite exact certificate; the obstruction is analytic. Compare the [unsigned full threshold 25](https://github.com/eliottcassidy2000/math/blob/d9d6c1d5a64ca7bd21abd9d322d3e70c14ba5b55/research/dyadic_four_exact_power_sums_sharp_twenty_five_slots_20261215.md) and [signed thresholds 7 and 15](https://github.com/eliottcassidy2000/math/blob/a0e1b23d11c8e4b83906e91bf9fa48402a70c0b3/research/roth-signed-dyadic-moments-sharp-seven-and-fifteen.md) for shorter packets.

## Label reduction and unit lift

Write Z=P₁, W=P₂, U=P₃, V=P₄, I=2U−4Z+W, J=V−2W. The labels are (Z mod 4,W mod 8,I mod 16,J mod 32), each obtained by summing four possible labels for x mod 4 with the prescribed signs. They form a group of 256 labels: the generators from x=0,1,2,3 are closed under adding inverses since the ambient finite group has exponent 32. The proof below computes this group directly. A seed occupying all four residues suffices for an exact lift: sign changes simply multiply columns by units in the [four-marked lift](https://github.com/eliottcassidy2000/math/blob/1769413789feaac3c26a85180b1ba4873d053449/research/roth_fourth_moment_full_marked_chart_and_sharp_25_slots_20261215.md). In particular the derivative and the first-bit point map retain their invertibility; the chart is unchanged modulo two. Arbitrary extra slots can be zero.

## The missing label at eighteen

For seventeen pluses and one minus, take label (0,0,8,0), e.g. target (Z,W,U,V)=(0,0,4,0). Let h,b,d be the signed counts of odd entries, entries 2 mod 4, entries 3 mod 4. Then V≡h mod 16 and the label coordinates are (h+2b+2d,h+4b,−h+12b+4d,−h+8b). Thus h=0 or 16. If h=0, J forces b≡0 mod 4 and I forces d≡2 mod 4, which is impossible because the odd shore has equal numbers of signs and can have at most one of each. If h=16 then J forces b≡2 mod 4, impossible on the even shore, whose signed count is zero and which can also have at most one of each. Padding plus signs with zero transfers this lower bound to every shorter length for a one-minus pattern.

## Reproducible exact certificate

Use a reachable state (label,occupied mask). The loop is an exhaustive induction by number of signs of each type; unsigned point labels generate the target group independently of the computation for length 19. Each of the 18 possible mixed sign counts realizes all 256 labels with mask 15. The unsigned length-19 patterns are not counted.

```js
const N=16384;
const code=(a,b,c,d)=>((a&3)<<12)|((b&7)<<9)|((c&15)<<5)|(d&31);
const read=t=>[t>>12,(t>>9)&7,(t>>5)&15,t&31];
const v=Array.from({length:4},(_,x)=>[x,x*x,2*x**3-4*x+x*x,x**4-2*x*x]);
const T=[-1,1].map(s=>v.map(w=>Array.from({length:N},
  (_,j)=>code(...read(j).map((a,k)=>a+s*w[k])))));
const group=new Set([0]);
for(const j of group) for(let x=0;x<4;x++) group.add(T[1][x][j]);
if(group.size!==256) throw Error('group');
const step=(a,s)=>{
  const b=new Uint16Array(N);
  for(let j=0;j<N;j++) if(a[j]) for(let x=0;x<4;x++){
    for(let m=0;m<16;m++) if(a[j]&(1<<m)) b[T[s][x][j]] |= 1<<(m|(1<<x));
  }
  return b;
};
const z=new Uint16Array(N); z[0]=1;
let row=[z];
for(let n=1;n<=19;n++){
  const last=row;
  row=Array.from({length:n+1},(_,m)=>m<n?step(last[m],1):step(last[m-1],0));
  if(n===18) {
    const missed=[...group].filter(j=>!row[1][j]);
    if(missed.length!==1||missed[0]!==code(0,0,8,0)) throw Error('lower');
  }
}
for(let m=1;m<19;m++) for(const j of group)
  if(!(row[m][j]&(1<<15))) throw Error('upper');
console.log('18 sign counts × 256 labels, all four residues');
```

This supplies an entirely local exact signed witness. The negative signs are in the packet **before** evaluation, unlike a contrast of two already-admitted terminal rows. It does not produce negative slips in the released source, a prime-independent arithmetic lattice, or a stronger source estimate. As in the [degree-three fixed-axis repair](https://github.com/eliottcassidy2000/abstract-structures/blob/a5284fefe28e30dec5a7b13526aaf9e656938c77/abstract-concepts/bandlimited-dual-versus-localized-unit-repair.md), retaining marks and minimizing the support are separate questions; [axis-shift Smith comparison](https://github.com/eliottcassidy2000/translations/commit/b32c3130a557327dc6950857843240f93c95b3c0) and the [marked Witt docket](https://github.com/eliottcassidy2000/each-problem/commit/594adfc908b68424e69cac5e9e20a6d0b802b8fc) are archive neighbors, not identifications.
