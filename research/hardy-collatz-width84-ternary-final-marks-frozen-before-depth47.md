# The last width-84 ternary marks are prefix labels, not suffix reads

[The two-depth-66-subtree audit](https://github.com/eliottcassidy2000/math/blob/a1e2e7f5ff0aafd6846a6a95c3b8261658d6008d/research/collatz-width84-two-depth66-subtrees-two-ternary-exponent-digits.md) shows that 14 final rows need one ternary exponent digit and two rows need two, in addition to parity and the dyadic exponent label. In fact all these digits can be attached **before any of the 18 suffix moves**. The first subtree's two-digit label is already fixed at move **44**; the second's at move **46**. No final carry read or phase lifting is required to compute this label on either subtree. The terminal coefficients of the square reads still depend on the suffix.

At landing 4, use inverse carry c at depth l and odd count h. For any genuine inverse path, integrality at this prefix gives
`27·2^l B+16c=0 mod 3^h`,
where `P B=8·3^20 b_e²+K`, `P=14755320499` and `K=92064214136`. If h≥26, divide the first congruence by 27 and recover `B mod 3^(h−3)`. Then `(PB−K)/(8·3^20)` gives `b_e² mod 3^(h−23)`. All future increases in length or odd count preserve this necessary residue, because the earlier integer inverse vertices are unchanged.

At the first hit of h=26, the two words give `b_e²=22,13 mod27`. Iterating the Pell unit in this small ring gives exact state period 18, and respectively
`e mod18 ∈ {1,10}` and `e mod18 ∈ {4,13}`.
Both branches therefore share the one-digit label `e=1 mod3`. The parity bit simply selects one of each pair. Before the first hit of 26, integrality forces at most the preceding mark; mod9 both targets give 4, with exponent classes `1,4,7,10,13,16 mod18`, so that residue alone cannot recover the second digit. These are the first depths at which this particular carry precision yields the two-digit label, not a lower bound on arbitrary prediction from the named branches. The 73 and 17 exceptions use *the same branchwise labels* as every other row in their respective subtrees.

For a replay using the [depth-66 source](https://github.com/eliottcassidy2000/math/blob/e787ebd6942e7a53d771c67220b8fe73c8079247/research/collatz-width84-two-residual-prefix66-subtrees.md), keep all definitions up to `const q=prefixes(R,false)` (exclude that line), then append:

```js
let out=[];
for(const {t:[,,,,word]} of R){
 let l=1,h=0,c=-14n;
 while(h<26){
   c*=2n;if(word[l++]==="1")c-=3n**BigInt(h++);
 }
 const m=3n**23n;
 if(16n*c%27n)throw Error("nonintegral division");
 const B=v_mod(-(16n*c/27n)*v_inv(2n**BigInt(l),m),m);
 if((v_P*B-v_K)%v_J)throw Error("bad B mark");
 const x=v_mod((v_P*B-v_K)/v_J*v_inv(8n,27n),27n);
 let a=1,b=1,e=0,ph=[];
 do{if(b*b%27===Number(x))ph.push(e);[a,b]=[(5*a+12*b)%27,(2*a+5*b)%27];e++;}while(a!==1||b!==1);
 if(e!==18)throw Error("period");out.push([l,Number(x),ph]);
}
if(JSON.stringify(out)!=="[[44,22,[1,10]],[46,13,[4,13]]]")throw Error(out);
```

This is the same phase-versus-endpoint distinction as the [short-register width-83 calculation](https://github.com/eliottcassidy2000/math/blob/c4fa0c28cc525d8c046879a11ca268a0c50b93a6/research/hardy-collatz-83-late-vetoes-short-ternary-registers.md). A prefix can fix the label while a later suffix still controls the endpoint. This note does not remove any coarse gate, count saved DFS visits, or close width 84 as a whole.
