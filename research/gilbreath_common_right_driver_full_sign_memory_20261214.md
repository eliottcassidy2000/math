# A shared Gilbreath right tape can hide all sign words

Extend [Kaczynski's delayed actual-prime alias](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) and [Euler's exact straddle budget](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md). The question here is how much one varying left gap can conceal when every input residue and the whole right tape are fixed.

**Sharp integer-tape theorem.** For r≥1 and M≥2 a single positive right tape and a single left seed residue mod M can give all 2^r strict left-edge sign words and, simultaneously, exactly min(2^r,M/gcd(M,2)) different terminal residues. No such fixed right-tape/residue family can have more terminal residues. A memory sufficient to identify the complete r-sign word therefore requires r bits in the worst case; if M/gcd(M,2)≥2^r even the terminal residue alone requires r bits. This does not assert that all later trajectories need to remember their whole histories.

## Construction and sharpness

Write T for the absolute-difference operator and b_j=(T^j g)_0 for the right driver. Every strictly positive integer driver b_0,…,b_(r−1) is realizable: take g_i=sum_(j≤i) binom(i,j)b_j. Every forward difference at index i has the same formula with the b-indices shifted, so it is strictly positive and the absolute rule follows it.

Start with ideal b_j=L·2^(r−1−j). At the first fold the domain (0,2^r L) splits into two equal intervals; on each, the first output ranges affinely over (0,2^(r−1)L). Repeat: at stage j every current interval splits in half and both new halves map bijectively to the next target interval. After r folds there are 2^r seed intervals of length L, with mutually distinct strict sign words. At their midpoints all fold differences have magnitude at least L/2. For prescribed residues of the b_j modulo M, perturb each ideal b_j by less than M and take in each ideal interval an integer x of one fixed residue x0 modulo M within M of its midpoint. At each fold the perturbation in the edge value is at most the preceding perturbation plus M by the triangle inequality. L>2(r+2)M therefore keeps all strict sign words.

For a sign word ε, the final affine formula can be written
```
F_r(x)=σ_0(x−b_0)−sum_(j=1)^(r−1) σ_j b_j
```
where the σ_j are its suffix products and range independently over signs. Prescribe x0−b_0≡1 and b_j≡2^j mod M. The signed sums are the 2^r consecutive odd integers from −(2^r−1) through 2^r−1, giving the claimed number mod M. Conversely, every sign word supplies at most one output residue on the fixed seed class. For even M all outputs have the same parity, since subtraction and absolute value are XOR mod 2. Zero comparisons add no extra output residues: choose either sign at the zero when expanding the affine formula. This proves optimality.

For actual arbitrary-depth prime packets the above construction is conditional on Dickson, with M chosen coprime to the product of primes ≤r+2 (in particular take a prime M>max(r+2,2^r)). Multiply the entire tape and seed bank by that product; this preserves the residue counts and branch words. All designated offsets are then congruent mod every small prime. Use disjoint large primes to cover undesignated intermediate offsets, prescribe the common base residue mod 2M, and apply the CRT/Dickson argument from Kaczynski's note separately to each packet. For a small prime dividing M this argument does not automatically give admissibility, so no arbitrary-M prime claim is made.

## Unconditional consecutive-prime banks
At r=3 and M=3, the exact shared tail is (12,6,9). The eight blocks in the first list below have identical prime labels modulo 6 and realize **all eight** strict sign histories. At r=3 and M=6, the exact tail (15,2,7) has six strict histories among the second list and reaches **all three** allowed terminal residues 1,3,5. These are distinct results: the maximal history bank need not have maximal terminal residue support at its chosen modulus. Neither bank is the anchored prime-2 wall.

```js
const u=[
[282769,282773,282797,282809,282827],
[622249,622277,622301,622313,622331],
[1060993,1061033,1061057,1061069,1061087],
[1518481,1518497,1518521,1518533,1518551],
[1839283,1839293,1839317,1839329,1839347],
[2824021,2824043,2824067,2824079,2824097],
[8101183,8101217,8101241,8101253,8101271],
[8865613,8865683,8865707,8865719,8865737]];
const v=[
[14969,14983,15013,15017,15031],
[426161,426163,426193,426197,426211],
[1428041,1428079,1428109,1428113,1428127],
[2199833,2199859,2199889,2199893,2199907],
[2757917,2758003,2758033,2758037,2758051],
[3884609,3884659,3884689,3884693,3884707]];
function isprime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function observe(P,M){
 const g=P[0].slice(1).map((x,i)=>(x-P[0][i])/2).slice(1);
 const words=new Set(),values=new Set(),res=new Set();
 for(const p of P){
  const actual=[];for(let q=p[0];q<=p.at(-1);q++)if(isprime(q))actual.push(q);
  if(actual.join()!==p.join()||p.some((q,i)=>(q-P[0][i])%(2*M)))throw Error('not consecutive or not same residues');
  const a=p.slice(1).map((x,i)=>(x-p[i])/2);let x=a.shift(),w='';
  if(a.join()!==g.join())throw Error('right tape');
  while(a.length){const y=x-a[0];if(!y)throw Error('zero sign');w+=y>0?'L':'R';x=Math.abs(y);for(let i=0;i+1<a.length;i++)a[i]=Math.abs(a[i]-a[i+1]);a.pop();}
  words.add(w);values.add(x);res.add(x%M);
 }
 return [words.size,[...values].sort((a,b)=>a-b),[...res].sort((a,b)=>a-b)];
}
const a=observe(u,3),b=observe(v,6);
if(JSON.stringify(a)!=='[8,[1,2,14],[1,2]]'||JSON.stringify(b)!=='[6,[1,3,5,7],[1,3,5]]')throw Error([a,b]);
console.log({a,b});
```
