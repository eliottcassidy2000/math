# Two nested tournament towers with independent spectral and Collatz clocks

The [transitive reversal polynomial](https://github.com/eliottcassidy2000/math/commit/ab8620f77427970622e6f0c05aeeb870aaa6ba4a) supplies two different exact reads of a single contact word: vanishing at 1 delays the first spectral change, while evaluation at 2 gives the integer Hamiltonian-path gap. Together with the [archived ordinal-join parity tape](https://github.com/eliottcassidy2000/math/blob/87c40a9ac52cb21741a256e1d8d4765be710cd39/05-knowledge/results/chanpak_collatz_exact_addresses_20261114/PARITY_TAPE.md) they give an independent two-clock construction.

**Theorem.** Given any sequence of odd-start binary words w_j of nondecreasing positive lengths t_j, and any designated next bits e_j, there are two induced-nested towers of labeled tournaments. At stage j they have the same order, both Hamiltonian-path counts have shortcut Collatz parity prefix w_j, and their next bits are e_j and 1−e_j, respectively. Meanwhile their reciprocal characteristic polynomials agree through a degree that goes to infinity; the desired first discrepancy may be prescribed as any nondecreasing sequence of odd degrees ≥3 (in particular it may be forced arbitrarily far beyond t_j). The boards differ only by reversal of the old marked transitive core. The newcomer sees that core by the same fixed contact word on both sides, and the rest is a common ordinal suffix.

This is about finite parity words of actual Hamiltonian counts, not universal descent or the existence of an infinite positive orbit with an arbitrary prescribed infinite word.

## 1. The two clocks on a signed contact polynomial

For a contact word x of length n on a transitive core, P(q)=sum_i (x_i−x_(n−1−i)) q^i. The linked reversal calculation gives
    F_+(z) − F_−(z) = z² P(1+z),
    H_+ − H_− = P(0) − P(2).
Start at x=10, P=1−q, ord_1 P=1 and v_2(P(2))=0.

- **Grow the spectral clock without changing the dyadic clock.** From x make x, complement(x), complement(x), x in order. Its polynomial is P(q)(1−q^n)(1−q^(2n)). The order at 1 grows by exactly two. At q=2 both factors are odd, so v_2(P(2)) is unchanged. The previous contact word remains the first block of the new core.
- **Grow the dyadic clock without changing the spectral clock.** Add h zero contact bits at each end. This multiplies P by q^h without changing its order at 1, and increases v_2(P(2)) by h. Once there has been positive padding, P(0)=0 permanently, so v_2(H_+−H_−)=v_2(P(2)) exactly.

At a stage with length t≥1, apply the required number of spectral lifts to reach the chosen odd discrepancy degree, and pad by the increase in t (at the first stage pad by t itself). Both operations preserve the old labeled core as an induced subtournament in forward and reverse order. They never touch the previous newcomer contacts. Common suffix vertices remain outside the core, with every core vertex and the newcomer pointing toward them.

## 2. Tune either common prefix, without moving either clock

An ordinal join multiplies Hamilton-path counts: every spanning path visits the ordered blocks in one contiguous run each. Its adjacency matrix is block upper triangular, so it multiplies reciprocal characteristic polynomials too. Hence an appended common block multiplies the difference polynomial by a factor with constant term 1, and the path count difference by an odd number. Neither clock changes.

For each h≥1 the transitive old core of length h+1 with one newcomer and contact word 10…0 has H=1+2^h, by the linked path count formula (or by direct counting). Its order is h+2. Multiplication by 1+2^h toggles bit h of any odd count and leaves all lower bits alone. These blocks, used at most once for each h=1,…,t, tune the first count to any specified odd residue modulo 2^(t+1), with at most t(t+5)/2 new vertices at that stage. Previously appended factors are odd and can be included in the tuning without removing any earlier vertices.

For the shortcut Collatz map T(n)=n/2 on even values and (3n+1)/2 on odd values, the first t+1 parities identify exactly one residue modulo 2^(t+1), as in [Terras's parity coordinates, stated by Lagarias](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=5). The elementary lift is that adding 2^t keeps the first t parities and changes the value after those steps by 3^a, where a is the number of odd steps and 3^a is odd. Therefore tuning the first count to w e forces the second to w(1−e). All old vertices of both charts remain induced after the tuning.

Enumerating odd-start words by length makes every finite such prefix occur infinitely often as a common prefix along one pair of towers. For t=1, choosing opposite next bits makes exactly one count descend at shortcut step 2 (for counts >1, which can always be ensured by a common odd multiplier congruent to 1 modulo 4). This is possible while the ordinary spectra agree to any prescribed finite depth.

## Replay

The sample stages use successive spectral lifts and check exact BigInt path counts via the path formula, exact signed binomial coefficients, and actual shortcut parity words. A row records core size, first spectral difference degree, first and second residues, and the two realized words:

```
[4,3,"1","3","10","11"]
[18,5,"1","5","101","100"]
[74,7,"9","1","1011","1010"]
[296,9,"7","15","1110","1111"]
[1188,11,"61","29","100111","100110"]
```

```js

const words=[["1","0"],["10","1"],["101","1"],["111","0"],["10011","1"]];
const val=n=>{let v=0;while(n%2n===0n){n/=2n;v++;}return v;};
const mod=(a,m)=>(a%m+m)%m;
function parity(n,k){let p="";for(let j=0;j<k;j++){const bit=n%2n;p+=bit;n=bit?(3n*n+1n)/2n:n/2n;}return p}
function H(x){let s=0n,w=0n,trans=0n;for(let i=0;i<x.length;i++){const b=BigInt(x[i]);if(!b){s+=w;if(i&&x[i-1]==="1")trans++;}w=2n*w+b;}return 1n+s+trans;}
function bin(i,k){if(i<k)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(i-j+1)/BigInt(j);return a;}
let x="10",L=0,M=1n,mord=1;
const bench=[];
for(let j=0;j<words.length;j++){
 const [u,e]=words[j],t=u.length;
 if(j){const X=x.replace(/[01]/g,d=>d==="0"?"1":"0");x=x+X+X+x;mord+=2;}
 const padding="0".repeat(t-L);x=padding+x+padding;L=t;
 const rev=[...x].reverse().join(""),a=H(x),b=H(rev);
 if(val(a-b)!==t)throw Error("dyadic clock");
 const d=2n**BigInt(t+1);let n=1n;while(parity(n,t+1)!==u+e)n+=2n;
 for(let h=1;h<=t;h++){const w=2n**BigInt(h);if((a*M^n)&w)M*=1n+w;}
 if(mod(a*M,d)!==n||parity(a*M,t+1)!==u+e||parity(b*M,t+1)!==u+(e==="0"?"1":"0"))throw Error("parity");
 for(let h=0;h<=mord;h++){
  let z=0n;for(let i=0;i<x.length;i++)z+=BigInt(+x[i]-(+rev[i]))*bin(i,h);
  if(Boolean(z)!==(h===mord))throw Error("spectral clock");
 }
 bench.push([x.length,mord+2,String(mod(a*M,d)),String(mod(b*M,d)),parity(a*M,t+1),parity(b*M,t+1)]);
}
console.log(JSON.stringify(bench));

```
