# Every axis of the eleven-axis ten-slot Pollock certificate is essential under deletion

[Riemann's eleven-axis certificate](https://github.com/eliottcassidy2000/math/blob/263858f88d1949e88c138366a6f90e0ccb5d2a7c/research/riemann-pollock-ten-slot-eleven-axis-certificate.md) constructs an antipodal half-bank whose first positive balanced multiset has ten slots, using ten named sign vectors of sum zero. Could one delete a coordinate, keep the ten projected labels, and rechoose signs on the rest of the smaller cube? **No for all eleven deletions**, even with unrestricted reorientation of all other antipodal pairs. This is not a lower bound of eleven for all banks.

## Odd-split obstruction

Suppose v_1,...,v_n are accepted sign vectors of sum zero, with n even. If an odd subset I with 3≤|I|≤n−3 has sum a sign vector s, its complementary subset has sum −s. An antipodal half-bank must choose one of s,−s. Choosing −s completes I in |I|+1 slots; choosing s completes the complement in n−|I|+1. Both are shorter than n. Repeats cause no problem in the model and can be distinct positive indices by period copies. This does not require the named vectors to span a separator hyperplane. In a sparse congruence realization it concerns exact sign balance, not all CRT solutions in small characteristic.

Consequently a proposed n-slot first balance must **block** every such odd split: along some selected axis, the subset's plus and minus counts differ by at least three. The n=10 candidate is a finite covering problem on 246 odd splits up to complementation (120 triples and 126 five/five splits). This is necessary, not sufficient for a first ten-slot balance.

## Eleven one-row certificates

Number the columns 1–10 and rows 1–11 as in the source. For each row the following split is blocked only by that row. Removing it forces a short balance whichever sign is chosen at the projected split sum. The pair of resulting lengths is (4,8) on a triple, (6,6) on a five-set.
```text
deleted axis   subset mask (bit 0 = first column)    split size
1              25                                     3
2              104                                    3
3              100                                    3
4              196                                    3
5              73                                     3
6              162                                    3
7              148                                    3
8              41                                     3
9              42                                     3
10             97                                     3
11             69                                     3
```
These particular entries all give (4,8); five/five splits obstruct some deletions too. The direct test below also counts candidate ten-axis covers after limited axis redesign. Among choices retaining exactly 9, 8 or 7 rows of the original and replacing the rest by fresh balanced cuts, respectively **4, 28, 282** cover all the odd splits. So the elementary obstruction is complete for pure deletion, but does not survive even one replacement. The 314 covers should not be reported as valid half-banks: the remaining antipodal sign choices can introduce other trades.

```js
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const orig=[31,391,651,817,713,419,181,301,465,115,583];
const witness=[25,104,100,196,73,162,148,41,42,97,69];
const bad=(r,s)=>Math.abs(2*pop(r&s)-pop(s))>=3;
for(let i=0;i<orig.length;i++){
 if(pop(witness[i])!==3||orig.some((r,j)=>bad(r,witness[i])!==(j===i)))throw Error("deletion "+i);
}
const all=Array.from({length:512},(_,i)=>2*i+1).filter(x=>pop(x)===5);
const fresh=all.filter(c=>!orig.includes(c));
const S=Array.from({length:1024},(_,i)=>i).filter(x=>pop(x)===3||(pop(x)===5&&(x&1)));
const mask=new Map(all.map(c=>[c,S.reduce((m,s,i)=>bad(c,s)?m|1n<<BigInt(i):m,0n)]));
const full=(1n<<BigInt(S.length))-1n;
function combinations(A,i,n,f,L=[]){
 if(!n){f(L);return;}
 for(;i<=A.length-n;i++)combinations(A,i+1,n-1,f,[...L,A[i]]);
}
const counts=[];
for(let t=0;t<=3;t++){
 let n=0;
 combinations(orig,0,10-t,old=>{
  const need=full^old.reduce((v,c)=>v|mask.get(c),0n);
  const news=fresh.map(c=>need&mask.get(c));
  combinations(news,0,t,newRows=>{if(newRows.reduce((a,b)=>a|b,0n)===need)n++;});
 });
 counts.push(n);
}
if(String(counts)!=="0,4,28,282")throw Error(counts);
```

Cross-checks: the [eight-slot Fano-cover obstruction](https://github.com/eliottcassidy2000/math/blob/c4286b95afc9a2e19d68c56c68ac14c513af1de2/research/pollock-eight-slot-seven-axis-tight-cover-no-extension.md) uses the triple case; the ten-slot problem also requires five/five splits. The [three-seam Gilbreath tetrahedron](https://github.com/eliottcassidy2000/math/blob/fb7a47fe6dc3b46cb74ddc6664c408f3b858507d/research/weil-selberg-sampling-gilbreath-tetrahedral-block-obstruction.md) has the reverse type of obstruction: individual choices lift but no sign choice works jointly. Here both signs of a single additional label force different short witnesses. The [cyclic majority-block classification](https://github.com/eliottcassidy2000/abstract-structures/blob/a7b1d8e5ba57e4138335d7d74d466c8ef3c25515/abstract-concepts/pollock-tripartite-four-five-cycle-majority-structure.md) rules out different short patterns in a graph subclass; the odd split argument is for sign vectors and does not assume graph cycles or a Frobenius lift.
