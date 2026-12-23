# Zero-regiment dual marked first-crossing, necklace census, and the 64-context read budget

Source: James Dean, [Papers 05, 08, 11, 14, 17](https://github.com/jackyreaps/zero-regiment-calculus/tree/main/collatz). The affine cylinder and carry-register identities are useful independently of the projected strict-descent map. The following uses the actual shortcut dynamics, not a projected replacement.

## 1. Exact paired-sign bridge, all lengths

Write T_s(x) = x/2 for even x, (3x+s)/2 for odd x, s=±1. For a binary itinerary w of length L, let a_j count its first j odd letters. The exact affine formula on its legal cylinder is

    2^j T_s^j(x) = 3^a_j x + s C_j,
    C_j = sum over odd letters i+1≤j of 3^(a_j-a_i-1) 2^i.

Every word gives exactly one residue r modulo M=2^L for T_+. Inductively at each step adding 2^j to the input changes the j-th quotient by odd 3^a_j and toggles the next bit. Negation conjugates T_+ to T_- on integers, so the minus residue is -r. Choose the SAME scale q=ceil(L/3)+1, and marks

    x=qM+r, y=(q+1)M-r, 0≤r<M.

Both marks are positive, obey w on their respective rails, and satisfy the exact seam identity

    T_+^j(x)+T_-^j(y)=(3^a_j/2^j)(x+y).

Claim: neither mark drops below its own start in the first L steps iff every nonempty prefix has 3^a_j>2^j. Necessity: at a contracting prefix their sum drops, hence at least one mark drops. Equality of powers is impossible for j>0. Sufficiency: on such a word C_j/3^a_j≤a_j/3, since each contributing prefix has 2^i/3^a_i≤1. Since 3^a_j−2^j is a positive integer, C_j/(3^a_j−2^j)≤(a_j/3)(2^j+1)≤(L/3)(M+1)<qM. Thus even the minus trajectory grows strictly at every prefix; the plus trajectory does as well. The paired physical mark needs only L+O(log L) binary digits. This is an exact finite gluing, not a proof that an arbitrary fixed positive input eventually descends.

## 2. Cycle-index count instead of enumerating trajectories

Let g_L be the count of these words, b_L=sum_{3^a>2^L} binom(L,a). Then

    G(z)=sum g_L z^L = exp(sum_{L≥1} b_L z^L/L),
    n g_n = sum_{j=1}^n b_j g_(n-j).

Proof (labeled cycle bijection). Give a odd letters weight log(3/2), b even letters weight -log2. Distinguish all letters by labels. No nonempty subset sums to zero; a generic sufficiently small perturbation preserves all subset signs and makes distinct subset means distinct. Start with a permutation of the labels whose every cycle has positive total weight. Rotate each cycle at the minimum of its cumulative centered sums (subtract the cycle mean); each resulting polygonal path lies strictly above its endpoint chord at interior vertices. Sort the cycles by increasing mean and concatenate. The convex minorant has exactly these successive chords, and all slopes are positive, so all nonempty prefixes are positive. Conversely take any positive-prefix linear ordering, cut at vertices of its lower convex minorant and regard each chord segment as a cyclic ordering. Its first slope is positive and later slopes increase. These two maps are inverses. Count cycles of length j with a allowed odd letters: the multivariate exponential series is exp(sum binom(j,a) x^a y^(j-a)/j over positive totals). Divide labeled order counts by a!b! and set x=y=z. This proves the identities.

First g_0..g_20:
    1,1,1,2,3,4,8,13,19,38,64,128,226,367,734,1295,2114,4228,7495,14990,27328.
g_64=27542195013871668.
Every positive-total word has a cyclic rotation with positive prefixes (rotate after a minimum partial sum), whence b_L/L≤g_L≤b_L. With alpha=log(2)/log(3), Stirling gives lim g_L^(1/L)=2^H2(alpha)=1.9318131064668753..., and the paired survival fraction has exponential rate 0.9659065532334377... . The exact first-exclusion frontier is 2g_(L-1)-g_L. This is a joint dual-rail bound, not a claim about every plus-rail seed.

## 3. At ten steps the 64 contexts have a nontrivial tournament/XOR dictionary

The first two bits are forced odd. In the remaining eight positions record the ZERO set, divide into blocks A,B,C of sizes 3,3,2. Positive-prefix constraints are exactly

    |A|≤1, |A∪B|_selected≤2, |A∪B∪C|_selected≤3.

(The intermediate inequalities are implied by the endpoint constraints.) This laminar Ferrers independence family has 64 words, by total odd count 7,8,9,10: 30,25,8,1. The next boundary allows either next bit; hence g_11=128. This is an actual 64-state arithmetic observer, not identity of the underlying states with the size-five metagraph or Rule30.

The difference set D={u XOR v} consists exactly of masks with nested selected counts ≤2,4,6: necessity by adding bounds; sufficiency by assigning selected indices alternately to the two rows in order. It has 212 masks, with 44 missing. Its complement is sum-free under XOR. To see this, a violation is of type A all three, first six at least five, or all eight at least seven. If both masks contain all A, their XOR has A=0, first six≤3,total≤5. If one has all A and the other first six≥5, then A intersection≥2, first six XOR≤4,total≤6. A mask of weight≥7 automatically has first six≥5. If both first-six counts≥5 their XOR first six≤2,total≤4. Hence any two forbidden masks have allowed XOR.

A fixed bank of six arbitrary linear XOR probes cannot distinguish: its kernel in F2^8 has dimension≥2, hence a triple of nonzero vectors with one the sum of the other two; it cannot fit in the sum-free complement. Seven fixed pair/singleton probes suffice: use missing kernel vector 00000111 (three A bits), two pair differences joining A, and all five remaining individual bits. Thus fixed linear optimum=7.

Adaptive pair/singleton tests still need seven. A six-deep binary tree on exactly 64 leaves has to bisect at every node. The singleton one-counts in the odd-word representation are 51,51,51,45,45,45,38,38. The only balanced pair probes are the three comparisons within B, by the elementary 64-mask census. By symmetry start with B1 XOR B2. On its equality branch the only balanced pair choices are B1 XOR B3 or B2 XOR B3. Take the unequal branch of that second read: exactly 16 words; their B zero-mask patterns are 001 (13 words: 4 with A empty, 9 with one A mark) and 110 (3 words: A empty, at most one C mark). On these 16 words, the one-count histogram across all 36 singleton/pair probes is {0:1,3:5,6:11,7:10,9:2,10:4,13:1,16:2}. No 8/8 split. Seven follows by using the fixed bank.

In contrast six adaptive probes of weight at most THREE suffice. Each decision mask below uses the last eight odd bits, least significant bit first; [mask, on1, on0], []=leaf. Every internal node bisects, with leaf count 64. This gives an exact 2→3 interaction threshold, with the same six-bit information entropy as the size-five tournament context.

    [24,[8,[67,[7,[32,[128,[],[]],[128,[],[]]],[3,[1,[],[]],[128,[],[]]]],[3,[1,[128,[],[]],[128,[],[]]],[36,[4,[],[]],[128,[],[]]]]],[67,[7,[32,[128,[],[]],[128,[],[]]],[3,[1,[],[]],[128,[],[]]]],[3,[1,[128,[],[]],[128,[],[]]],[36,[4,[],[]],[128,[],[]]]]]],[40,[67,[7,[8,[128,[],[]],[128,[],[]]],[3,[1,[],[]],[128,[],[]]]],[3,[1,[128,[],[]],[128,[],[]]],[12,[4,[],[]],[128,[],[]]]]],[3,[1,[64,[128,[],[]],[128,[],[]]],[64,[128,[],[]],[128,[],[]]]],[4,[64,[128,[],[]],[128,[],[]]],[64,[128,[],[]],[128,[],[]]]]]]]

Independent replay code:

```js
let W=[];
for(let z=0;z<1024;z++){
 let a=0,ok=true;
 for(let j=1;j<=10;j++){a+=(z>>(j-1))&1;if(3**a<=2**j){ok=false;break}}
 if(ok)W.push(z>>2)
}
const D=new Set;for(const u of W)for(const v of W)D.add(u^v);
const pc=x=>{let n=0;while(x){n++;x&=x-1}return n};
const missing=Array.from({length:256},(_,i)=>i).filter(i=>!D.has(i));
if(W.length!==64||D.size!==212||missing.some(a=>missing.some(b=>!D.has(a^b))))throw Error("difference");
const tree=[24,[8,[67,[7,[32,[128,[],[]],[128,[],[]]],[3,[1,[],[]],[128,[],[]]]],[3,[1,[128,[],[]],[128,[],[]]],[36,[4,[],[]],[128,[],[]]]]],[67,[7,[32,[128,[],[]],[128,[],[]]],[3,[1,[],[]],[128,[],[]]]],[3,[1,[128,[],[]],[128,[],[]]],[36,[4,[],[]],[128,[],[]]]]]],[40,[67,[7,[8,[128,[],[]],[128,[],[]]],[3,[1,[],[]],[128,[],[]]]],[3,[1,[128,[],[]],[128,[],[]]],[12,[4,[],[]],[128,[],[]]]]],[3,[1,[64,[128,[],[]],[128,[],[]]],[64,[128,[],[]],[128,[],[]]]],[4,[64,[128,[],[]],[128,[],[]]],[64,[128,[],[]],[128,[],[]]]]]]];
function verify(S,t){if(!t.length){if(S.length!==1)throw Error("leaf");return}
 let [q,u,v]=t,A=S.filter(w=>pc(q&w)%2),B=S.filter(w=>!(pc(q&w)%2));
 if(pc(q)>3||A.length!==B.length)throw Error("probe");verify(A,u);verify(B,v)}
verify(W,tree);
```

## 4. Further exact finite test, unpadded marks

A separate DFS visits only positive-prefix words, carrying the least positive minus seed n in [1,2^j], its actual endpoint z, 3^a and 2^j. To extend one letter, choose n or n+2^j, with endpoint z or z+3^a, take the actual shortcut step, and retain only coefficient-expanding prefixes. Through 32 all marked endpoints were ≥ their own starting seed; there are 41,347,483 surviving words at depth 32. All arithmetic is exact (integers in the safe range). This shows no unpadded **minus** obstruction through depth 32, not an all-depth statement. In the minus direction the displacement strictly increases with the lift parameter for coefficient-expanding words, so testing these least positive representatives suffices at each prefix.

```js
let L=32,c=Array(L+1).fill(0);
function go(j,n,z,p,m){c[j]++;if(z<n)throw Error("counterexample");if(j===L)return;
 for(let b=0;b<2;b++){let u=n+b*m,v=z+b*p,bit=v%2,pp=bit?3*p:p,mm=2*m;
 if(pp>mm)go(j+1,u,bit?(3*v-1)/2:v/2,pp,mm)}}
go(0,1,1,1,1);if(c[L]!==41347483)throw Error("count");
```

## Archive transfer
- [Ferrers dual carry transducer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/collatz-odd-table-dual-carry-join-transducer.md): nested prefix constraints are exactly a staircase ideal; the two-row difference bank reads doubled capacities, not just the parity of total area.
- [Gauss first-kill necklace frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/gauss-first-kill-necklace-packed-frontier.md): the positive-cycle factorization replaces global visitation by canonical cut; opposite to a bare period census, the convex minorant records ordered layers.
- [Gauss excess-tariff transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/gauss-collatz-excess-tariff-transfer-leading-families.md): the first-exclusion counts arise from exact prefix excess, not an annealed approximation.
- [Golden marked tournament orbit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/gauss-orbit-stabilizer-path-budget-and-golden-mark.md): fixed and adaptive observation differ here even though the two rows share one exact arithmetic mark. For absolute shtuka, the lesson is to retain the *choice* of the next mixed read, not assume a fixed linear chart of dimension log2 of the state count.
- Gilbreath/Rule90: the same two-color nested capacity condition determines which XOR differences are physically possible, then the sum-free excluded set prices the missing mixed read. Applying the method to actual prime gap words still requires prime adjacency constraints.
