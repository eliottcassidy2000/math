# A common Collatz suffix across the two spill halvings

Keep the same seed B=2^(3k)m, k≥7, m≡1 (mod 8), and the same inverse suffix across landings; put Z=9^k m. If a path starts at landing Y, its source-plus-landing read is y+Y modulo 2^b after b shared final moves. The normalized carry y is common because the inverse slope has 2-adic valuation equal to the number of moves. This holds independently of each path's fresh first move.

The [fixed-rung seven-bit dictionary](https://github.com/eliottcassidy2000/math/blob/10fc99ca7ea99a826966c6b1a74dd09ff8005f16/research/heraclitus-collatz-common-suffix-fixed-rung-dyadic-boundary.md) gives y=11 mod 32 from landings 4 and 5, and y=23−4Z/3 mod 128 when landing 3k−2 is also marked. Division by 3 is dyadic. These refinements do not disappear on the marked Pell seeds: the [Pell isometry](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) maps each exponent parity onto 64Z₂, and each original integrality class has modulus with exactly one factor of 2. CRT realizes every admissible m class to arbitrary finite dyadic precision on each of the four branches. The original two joins hold on sufficiently large representatives. This realizes seed marks, not a third join.

All landings 3q, 1≤q≤k, forbid that common suffix: the landing is −5 mod 8 for q<k and 4 mod 8 at q=k, respectively giving the nonsquares 6 and 7 mod 8 after adding y. Landing 3k−1 is already forbidden by the seven-bit dictionary.

The two next landings are (Z−5)/2 and (Z−5)/4. The first has a unit raw read and passes exactly when Z=1 mod 16. In that case the second read is 2 or 6 mod 8. So the spills can never both pass with the same suffix and rung, even without the mark at 3k−2.

With that additional penultimate mark, the second spill alone can be added by a suitable shared suffix on exactly seven classes of Z modulo 512: **105, 217, 233, 281, 361, 473, 489**. Its read modulo 128 is (261−13Z)/12, interpreted by exact division by 4 and then modular division by 3. It runs once across the 64 even residues; the seven even square residues are 0,4,16,36,64,68,100. Any of these seven can be refined into a 2-adic square without changing y mod 128. For the zero residue, choose the read 256 mod 2048; the other six need at most nine bits. The parity decoder realizes the chosen address as a shared eleven-move suffix, enough to force the test independently of earlier carry. The first spill selects refinements y=43 or 107 mod 128; the second selects y=11 or 75 mod 128.

Thus after fixing a rung, the exponent-clock proportions with a suitable common suffix are 1/2 for the first spill and 7/64 for the second, disjoint. These are proportions for passing dyadic guards only. They do not assert integer rivals or certified descent.

~~~js
const mod=(a,m)=>(a%m+m)%m;
const sq=new Set(Array.from({length:128},(_,i)=>i*i%128));
const first=[],second=[],fa=new Set(),sa=new Set();
for(let z=1;z<512;z+=8){
 const y=mod(23-4*43*(z%32),128);
 const a=sq.has(mod(y+(z-5)/2,128)),b=sq.has(mod(y+(z-5)/4,128));
 if(a&&b)throw Error("simultaneous");
 if(a){first.push(z);fa.add(y)}
 if(b){second.push(z);sa.add(y)}
}
if(first.length!==32||String(second)!=="105,217,233,281,361,473,489"
   ||String([...fa].sort((a,b)=>a-b))!=="43,107"||String([...sa].sort((a,b)=>a-b))!=="11,75")
 throw Error("spill ledger");
~~~
