# Arbitrary prescribed finite joint residue statistics do not force a binary wall

The [fixed-wheel synthetic obstruction](https://github.com/eliottcassidy2000/math/commit/fb998bc01522a62502bed501f20410fc9aecd5a8) keeps every top half-gap in one lattice and therefore freezes the label residue modulo 3. The [binary-normal sparse-pulse obstruction](https://github.com/eliottcassidy2000/math/commit/f99553edeebb994c165126fd37a5869726c18aed) concerns a different issue, the timing of binary signals. A warm-up carrier lets us improve the first synthetic test and prescribe an arbitrary finite order of *joint* residue statistics, including at modulus 3.

**Claim.** For every r≥1 there is an increasing odd integer tape q_i with q_i∼i log i and q_(i+1)−q_i∼log i. At each fixed modulus m the tape eventually consists of units; each ordered j-tuple of units mod m for j≤r has limiting frequency φ(m)^(-j). At moduli coprime to 3 this holds for all j; in particular the mod-four colors are binary normal. Yet every fixed Gilbreath column has infinitely many heights at least 3. This is a synthetic tape, not a construction of consecutive primes.

## A periodic carrier that dies

Take a cyclic binary de Bruijn word of order r and length L=2^r, interpreted as label residues 1 and 2 modulo 3. An Euler circuit on the binary (r−1)-word overlap graph gives such a cycle. Prescribe q_i mod 3 by that word. The required normalized-gap residue h_i∈{0,1,2} is determined by 2(h_i+1)=q_(i+1)−q_i mod 3.

View the cyclic h word as an actual integer carrier. Its cyclic absolute differences become zero by depth 2L. At L steps its parity is zero by (I+S)^L=I+S^L on this ring in characteristic two, and the maximum is still at most 2. The row is therefore over {0,2}. Another L steps are the same XOR dynamics scaled by 2 and give the zero row. This works for every prescribed binary cyclic word of that length, no search for a favorable word is needed.

## Keep its comparison signs while programming the other residues

Choose an increasing sequence of active moduli W_i, divisible by 6, eventually divisible by each fixed modulus and bounded by (log i)^(1/3) for large i. For instance activate successive least common multiples only past sufficiently late thresholds. At index i prescribe the target label at all active prime powers, with its residue modulo 3 fixed to the cyclic word. Independently at every time and prime use consistent uniform p-adic unit digits, except for that prescribed first ternary digit. Thus 2-adic target labels are always odd. Require the next label to meet these CRT conditions.

Take B_i divisible by 3 within O(1) of (log i)/2 and K_i≡1 mod 3 within O(1) of (log i)^(2/3). Choose the actual normalized gap g_i=(q_(i+1)−q_i)/2−1 in the prescribed congruence class nearest B_i+K_i h_i. The available spacing is at most W_i: at odd prime powers division by 2 is legal, and at a power of 2 the prescribed difference between odd labels is even. The error is o(K_i); also K_i=o(log i). This gives the stated gap and position asymptotics. In particular g_i≡h_i mod 3.

On each window of fixed depth ≤2L, the values B_(i+s),K_(i+s) differ from their values at i by O(1) over its bounded range. The first difference cancels the common B_i. The sup-norm error through any fixed number of cuts grows by at most a factor two per cut, so the actual rows still agree with the scaled carrier to o(K_i). If carrier parents differ, the actual comparison sign eventually agrees. If they tie, the actual parents have identical residues modulo 3 by induction; either sign gives residue zero. Thus the residues of the literal rows agree with those of the carrier, uniformly sufficiently far out. Discard a finite start. The whole row at depth 2L is now divisible by 3, and every subsequent row stays in that lattice.

## Frequencies and persistent orange

For each fixed modulus once activated, the CRT choice realizes its prescribed unit digits. For any one word length, separate sample starts into residue classes with disjoint word windows and fixed carrier phase; the strong law gives the appropriate frequencies of all the independent digits. Average over the carrier phases. Its ternary first-digit word has uniform j-window frequencies for j≤r by de Bruijn, so the full joint unit law follows. When 3 does not divide the modulus, there is no prescribed digit and no length restriction. All these countably many frequency assertions hold on one choice of the digits.

For any fixed column, the parity at depth t≥1 is the (t+1)st binomial-transform coefficient of its mod-four color tail: the initial normalized gap parity is c_i+c_(i+1)+1 and the constant dies after one cut. A binary tape is eventually periodic iff its binomial transform is: the generating functions are related by the invertible rational substitution z/(1+z) with prefactor 1/(1+z), and over F₂ rationality is equivalent to eventual periodicity. Normal mod-four colors cannot be eventually periodic. Consequently odd heights occur infinitely often in each fixed column, and beyond lattice entry every positive odd height is at least 3. Even arbitrarily high prescribed finite joint word statistics for **all** fixed moduli cannot by themselves force a binary wall. A condition about actual prime consecutiveness or correlations at unbounded scales may still distinguish the real prime input.

## Replay

Check extinction for carrier orders one through eight, then keep the same modulo-three residues under bounded periodic perturbations of a strongly scaled carrier. The proof above handles slowly varying scale and programming joint residue laws on the half-line.

```js
const ck=(x,m)=>{if(!x)throw Error(m)};
const D=x=>x.map((a,i)=>{const b=x[(i+1)%x.length];return a>b?a-b:b-a});
const mod=(x,p)=>(x%p+p)%p;
function db(r){
 const m=2**(r-1)-1,seen=new Uint8Array(m+1),W=[];
 function go(v){while(seen[v]<2){const b=seen[v]++;go((2*v+b)&m);W.push(b)}}
 go(0);return W.reverse();
}
for(let r=1;r<=8;r++){
 const w=db(r),L=1<<r;
 ck(w.length===L&&new Set(w.map((_,i)=>Array.from({length:r},(_,j)=>w[(i+j)%L]).join(""))).size===L,"de Bruijn");
 const g=w.map((v,i)=>mod(2*(w[(i+1)%L]-v)-1,3));
 let u=g;for(let j=0;j<2*L;j++)u=D(u);
 ck(u.every(x=>x===0),"carrier extinction");
 const K=3n*(1n<<BigInt(2*L+10))+1n;
 for(let s=1;s<=4;s++){
  let v=g.map((a,i)=>1200n+K*BigInt(a)+3n*BigInt((i*i+17*i*s+7*s)%31));
  for(let k=0;k<2*L;k++)v=D(v);
  ck(v.every(x=>x%3n===0n),"signed carrier perturbation");
 }
}

```
