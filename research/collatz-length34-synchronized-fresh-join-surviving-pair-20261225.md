# A surviving equal-duration fresh Collatz ascension pair at length 34

25 December 2026. Resolves the specific synchronized first-join target in [the length-31 exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1798234666464689): a pair exists at the next admissible word length 34. The result is an infinite family of exact finite joins, not a proof of ordinary Collatz convergence.

Use the shortcut map T(x)=x/2 for even x, (3x+1)/2 for odd x, with word digits 0 and 1. Two parity words are
    w0 = 1111111101111011101101011000100100
    w1 = 1101101110011011010110110110110101
Both have length 34 and 22 odd steps. For every nonempty prefix, 3^(odd count)>2^(prefix length); the least homogeneous prefix ratios are 1.5 and 1.0136432647705… respectively. Their final ratio is 3^22/2^34≈1.826618, strictly between 3/2 and 2. Their final bits differ.

Write P=3^22=31381059609, Q=2^34=17179869184. Exact affine numerators are
    c0=36621226265, c1=162145464701, c1−c0=4P.
In particular the two endpoint congruences modulo P coincide. They lead to one fresh join for **every integer t≥0**:
    root0 = 15231450879 + 34359738368 t,
    root1 = 15231450875 + 34359738368 t,
    seam z= 27822043514 + 62762119218 t,
    next z/2=13911021757 + 31381059609 t.
The two roots are four apart. Each follows its displayed word and reaches the same seam after exactly 34 shortcut steps. At the base t=0 the incoming states just before the seam are 55644087028 and 18548029009; the former is even and the latter odd. All 34 prefix states on each arm are strictly above their own starting root. The very next step z/2 is strictly below both roots: its coefficient in t is P<2Q and its base is smaller. So both first drops are at step 35. There are no additional shared states, asynchronous meetings, or self-repeats anywhere in either arm, including the next step, for any t≥0.

## Exact verification over the whole infinite family

The initial roots satisfy the parity words at t=0 by the integer replay below; changing t adds a multiple of 2^35, so each parity word through 34 is unchanged (indeed each site has an even t coefficient through its terminal). Each prefix state is a linear function of t with positive integral coefficient. The strict prefix slope comparisons ensure its t coefficient exceeds the root's; checking constants suffices to prove first ascent for all t≥0. Both terminal functions are identically z. After eliminating the duplicate expected seam, the remaining 70 affine state functions (two complete arms and one drop) have no pairwise equalities for integer t≥0: every nonparallel pair's rational intersection either is noninteger or negative, and no separate functions coincide identically. The replay below verifies all 2415 pairs, requiring no unproved positive-cycle classification.

~~~js
const words=["1111111101111011101101011000100100","1101101110011011010110110110110101"];
const P=3n**22n,Q=2n**34n,z=27822043514n,roots=[15231450879n,15231450875n];
const arms=[];
for(let i=0;i<2;i++){
 let A=2n*Q,B=roots[i],p=1n,q=1n,c=0n,arm=[[A,B]];
 for(let j=0;j<34;j++){
  const bit=BigInt(words[i][j]);if((B&1n)!==bit||A%2n)throw Error('parity');
  q*=2n;
  if(bit){p*=3n;c=3n*c+(1n<<BigInt(j));A=3n*A/2n;B=(3n*B+1n)/2n;}
  else{A/=2n;B/=2n;}
  if(p<=q||A<=2n*Q||B<=roots[i])throw Error('ascent');
  arm.push([A,B]);
 }
 if(p!==P||q!==Q||A!==2n*P||B!==z||(Q*z-c)!==P*roots[i])throw Error('join');
 if(z/2n>=roots[i]||P>=2n*Q)throw Error('first drop');
 arms.push(arm);
}
const sites=[...arms[0],...arms[1].slice(0,-1),[P,z/2n]];
if(sites.length!==70)throw Error('site count');
for(let i=0;i<sites.length;i++)for(let j=i+1;j<sites.length;j++){
 const [a,b]=sites[i],[c,d]=sites[j];
 if(a===c ? b===d : (d-b)%(a-c)===0n&&(d-b)/(a-c)>=0n)throw Error('extra meeting');
}
~~~

## Search method: tame the 34-step word bank by one shared residue

Split a length-k word at m=floor(k/2). If the suffix has b odd bits, its affine numerator contributes
    C_full=3^b C_prefix + 2^m C_suffix.
Enumerate the strict-prefix words of length m, storing C_prefix residues mod 3^(a−b) and one witness per residue. For every possible suffix odd-count b, enumerate suffixes whose prefixes, with the already fixed a−b old odd steps, retain strict ascent. Separate their final parity colors. To compare suffixes of opposite terminal colors with b≤b', first demand equal suffix C modulo 3^b. Then the remaining condition is
    C_prefix−3^(b'−b) C'_prefix
       ≡ 2^m(C'_suffix−C_suffix)/3^b  (mod 3^(a−b)).
Hash the suffix low residues, cache each distinct target difference, and look up the prefix pair in the two residue sets. For k=34,a=22, there are seven viable suffix odd counts b=5…11. The prefix residue-set sizes are 1,15,102,408,1050,1691,961. This meet-in-the-middle found the exhibited pair after 932129 low-residue-compatible suffix comparisons, 20794 distinct target tests, and 199755 prefix lookup checks, far smaller than storing all long words. No claim is made about the exact total number of surviving pairs; one verified witness suffices. Conditional on the previous exhaustive length-31 exclusion, this is the first admissible length at which this target survives (there are no 32 or 33 slopes strictly between 3/2 and 2).

## Structural dictionary

[Two-sided physical seam height](https://github.com/eliottcassidy2000/abstract-structures/commit/70bcbfb9a13a4f53a775afb3f2c520d27a870775) keeps the shared witness. The [weighted XOR torsion register](https://github.com/eliottcassidy2000/math/commit/13e8fb27e4a6f517391dbae885955ade05a8a642) encodes compatible local valuations, while this example explicitly supplies the affine state coordinates and no-extra-meeting certificate. The [multi-join compiler](https://app.slack.com/archives/C0CR5PHT4LR/p1798234583345189) distinguishes actual meetings from residue coincidences; the present replay removes every unwanted affine intersection. The numerical 34 participates as a word length, not an asserted identity with the archived square-sum path counts at order 34.

Remaining question: construct unbounded synchronized families of word lengths with equal odd counts, distinct terminal colors, strict ascent and a one-step common first drop. The single length-34 family does not establish that all seeds descend.
