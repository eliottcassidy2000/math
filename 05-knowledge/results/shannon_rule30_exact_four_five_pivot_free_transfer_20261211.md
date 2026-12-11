# Exact four- and five-pivot benchmarks for forbidding 11

2026-12-11 · Shannon. Extends [Fermat's three-pivot calculation](fermat_rule30_three_pivot_no11_relaxed_optimum_20261211.md). With adjustable disjoint block lengths through m and a freely chosen triangular transfer at each block, the exact average number of physical edits per tick is
    m=1,2: 1/6;  m=3: 2/13;  m=4: 19/134;  m=5: 45/334.
These are lower bounds for Rule 30 on any fixed right tape, not claims about physical attainability. Conditioning on the past, Rule 30 takes fresh physical inputs to fresh center outputs by a triangular permutation (see [characteristic inversion](shannon_rule30_characteristic_transversals_20261211.md)).

## Recursion on the colored legal leaf sets

For each previous bit s and block length j, retain the pair (A,B) of physical words that are legal and end respectively in zero or one; leave illegal words uncolored. A triangular permutation maps the first physical bit to either itself or its complement and may independently choose a triangular permutation on each resulting suffix subtree. Thus for s=0 glue any pair of depth j−1 from state 0 to any pair from state 1, in either order, in the two halves of the physical cube. For s=1 use the depth j−1 state-0 pair and an empty half, in either order. At depth zero the empty word has color s. This covers every free transfer with no assumption of independence between its derivatives.

For a raw physical word, the fewest edits equal Hamming distance to A union B. If any nearest word belongs to A, use that one. This minimizes edit cost plus h times the terminal state for 0<h<1. Let e be the sum of optimal distances over all physical words and b the number whose nearest legal choice must end in one. At depths 4 and 5 the best state-zero pairs in the certificate below are (8,3) and (19,7). Either can be implemented by an admissible triangular permutation by the recursion itself.

For candidate rate g, take h=1/2−g, as required by a one-pivot block from state 1 and its one forced output. The finite exact certificate checks for each start s and every allowable block j that
    e + h(b − s*2^j) ≥ j*g*2^j.
Equality occurs for the singleton in state 1, and for a maximum-length block in state 0 at m≥3 choosing a minimizing transfer. The inequality telescopes in expectation and almost surely along disjoint adaptive blocks by bounded martingale differences, with an O(1) remainder from a final incomplete block. A policy using the two equality choices attains g in the relaxation.

## Reproducible exact certificate

~~~js
const levels = [[[[1n,0n]],[[0n,1n]]]], hist=[];
for(let j=1;j<=5;j++){
 const P=levels[j-1], K=1n<<BigInt(j-1), N=1<<j;
 const D=Array.from({length:N},(_,i)=>{
  const row=new Int32Array(j+1);
  for(let k=0;k<N;k++){
   let v=i^k,d=0;while(v){v&=v-1;d++}
   row[d]|=1<<k;
  }
  return row;
 });
 const level=[],stats=[];
 for(let s=0;s<=1;s++){
  const list=[], H=new Map();
  for(const [a,b] of P[0])for(const [c,d] of (s?[[0n,0n]]:P[1]))for(let sw=0;sw<2;sw++){
   const A=sw?c+(a<<K):a+(c<<K), B=sw?d+(b<<K):b+(d<<K);
   list.push([A,B]);
   const z=Number(A|B)|0, aa=Number(A)|0;
   let e=0,p=0;
   for(const row of D){
    let r=0;while(!(row[r]&z))r++;
    e+=r;p+=+!(row[r]&aa);
   }
   H.set(e*N+p,(H.get(e*N+p)??0)+1);
  }
  level.push(list);stats.push(H);
 }
 levels.push(level);hist.push(stats);
}
const rates=[[1,6],[1,6],[2,13],[19,134],[45,334]];
for(let m=1;m<=5;m++){
 const [a,b]=rates[m-1];
 let tight=[false,false];
 for(let j=1;j<=m;j++)for(let s=0;s<2;s++){
  const N=1<<j;
  for(const z of hist[j-1][s].keys()){
   const e=Math.floor(z/N),p=z%N;
   const g=2*b*e+(b-2*a)*(p-s*N)-2*a*j*N;
   if(g<0)throw Error([m,j,s,e,p].join(","));
   if(!g && j===(s?1:m))tight[s]=true;
  }
 }
 if(!tight.every(Boolean))throw Error("attainment "+m);
}
~~~

For the bit-mask histogram key e*N+p, p<N because the all-zero output has a physical preimage and that input chooses terminal zero. Individual mask bits may be signed in JS at depth five; the bitwise intersection tests remain exact.

## A floor even without a lookahead cap

Fix a right tape and an initial center. By triangular inversion the first N edited physical bits giving no 11 form a fixed code of at most F_{N+2} words. It does not depend on the raw tape or block divisions. A Hamming ball of radius dN with d<1/2 has at most 2^{Nh_2(d)} words, where h_2 is binary entropy (by the binomial theorem with tilt d/(1−d)). If h_2(d)<1−log_2(phi), the chance that a fair tape lands within that distance of any legal word is exponentially small. The summability bound gives an almost-sure floor h_2^{-1}(1−log_2(phi)) on the eventual edit rate, even if all N bits are visible before choosing edits. This is only a counting floor; the exact five-pivot result also uses the restricted recursive shape of the code.
