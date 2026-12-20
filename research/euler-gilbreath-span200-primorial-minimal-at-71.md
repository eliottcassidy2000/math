# The span-200 fence at cutoff 71 needs every prime through 71

The [sharp largest-prime certificate](https://github.com/eliottcassidy2000/math/blob/b7bf75e97a5e26da20b6954194070aa294624f87/research/gilbreath-span-200-sharp-largest-fence-prime.md) rules out cutoff 67. The stronger retained-prime test shows that **every** prime through 71 is necessary when no prime above 71 is permitted. Thus the [explicit 71-fence](https://github.com/eliottcassidy2000/math/blob/caeec81b03fe5eae27fd1fb43f1e2a06c49c20e6/research/euler-gilbreath-span-200-smaller-composite-fence.md) has the unique minimum possible modulus among 71-smooth fences, namely the primorial 71#. The residues themselves need not be unique.

## Exhaustive replay

Use the [earlier 67 certificate](https://github.com/eliottcassidy2000/math/blob/b7bf75e97a5e26da20b6954194070aa294624f87/research/gilbreath-span-200-sharp-largest-fence-prime.md)'s exact JS search. Append 71 to P. The search state has the uncovered offsets and a bitset of spent primes; pre-spending a prime at the root forbids it without changing the search. Replace the final assertions by this loop:
```js
const full=(1n<<BigInt(U.length))-1n;
for(let j=0;j<P.length;j++){
  failed.clear();
  if(exact(full,1<<j)) throw Error("omissible "+P[j]);
}
```
All seventeen calls return false, including the earlier 71 omission. Caching the mask-to-weight function separately for the two weight arrays changes no decision.

To test a missing prime from {2,3,5}, keep all the others at their only eligible covering residue (2:1, 3:1, 5:3 in offset coordinates). Using an available small prime can only help, so this preserves exhaustiveness. In the same search replace U and w by the following, enumerate missing=2,3,5, and use no pre-spent primes:
```js
const U=Array.from({length:201},(_,t)=>t).filter(t=>
 !V.includes(t)&&![[2,1],[3,1],[5,3]].some(([p,r])=>p!==missing&&t%p===r));
const w=U.map(()=>1);
```
The uncovered list sizes are 96,70,57. All three return false, with respectively 0,1,37 infeasible branch states entered into the memo table. The first is already eliminated by counting capacity: 91 possible covers for 96 required offsets.

These are exact local exclusions even if the modulus is allowed to contain prime powers, which provide no extra covering residue at their prime. Dirichlet rules out eventual compositeness if an unprotected form remains coprime to the modulus. The result does not exclude a smaller product containing a prime above 71, and it is not a consecutive-prime realization.