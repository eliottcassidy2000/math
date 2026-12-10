# The compact common-frequency witness needs only 40 actual sites

Euler's [eight-address construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796865988336929) fits the sharp overlapping obstruction into 22 types including zero, but large multiplicity tags are not needed. Here there are two inequivalent **even \([40,6,10]\)** binary dependency codes with identical **named** unmarked and one-deletion weight ledgers. Their flat two-deletion decks already differ (107 distinct ledger bins have different multiplicities). The geometry is still the [sharp common-frequency two-direction circuit](slack_seminar_common_frequency_sharp_genuine_2k_plus_10_20261210.md), with the optional zero-pair coordinate omitted and two small balanced weight increments replacing the tagging.

## Compact specification

Use binary integers \(0,\ldots,63\) as generator columns. The shared subspace is \(K=\{0,\ldots,7\}\), \(h=1\), and the four rail representatives are \(8,16,32,56\), which sum to zero. In the two-dimensional quotient \(K/\langle h\rangle\), set \(u=1,v=2,b=u+v=3\), and anchor addresses \((0,0,b,0)\). The two rail coefficients in each direction are proportional to
\[
 \chi(c_i)(3+\chi(w)),\ \chi(c_j)(3-\chi(w)),
\]
where \(w=u\) for rails 1 and 2 and \(w=v\) for rails 3 and 4. Both address-pairs in the odd support of each rail survive and both response pairs are missing. The base emits no odd coefficient except possibly a constant on the odd sector, from its zero pair.

The following are precisely the nonzero multiplicities in the first code; the second translates the entire final rail by \(h\), keeping the coordinate names and multiplicities aligned:
\[
\begin{array}{c|l}
\text{base}& 2,3,4,5\text{ once each}\\
\text{rail }1&8:5,\ 9:2,\ 10:2,\ 11:1\\
\text{rail }2&16:4,\ 17:1,\ 18:1,\ 19:2\\
\text{rail }3&34:3,\ 35:2,\ 38:4,\ 39:1\\
\text{rail }4&56:4,\ 57:1,\ 60:1,\ 61:2 .
\end{array}
\]
Changing the original \(2\pm\chi(w)\) profiles to \(3\pm\chi(w)\) maintains the equal product of hyperbolic sine factors: their magnitudes exchange between the two paired rails. The balanced increments of one on each site in the pairs \(\{8,9\},\{34,35\}\) do not affect any odd Fourier coefficient. Therefore the proof of named one-mark blindness still applies. XOR of all 40 columns is zero in both charts, proving evenness, and direct evaluation of the 63 nonzero linear functionals gives minimum weight 10.

For an intrinsic separation without assuming the rails can be located from multiplicity tags, the two-deletion ledger
\[
 (0,10,12,14,16,18,18,18,18,20,20,20,20,22,22,24)
\]
occurs **9** times in the first chart and **14** times in the second. This proves inequivalence under all coordinate permutations.

## Minimal within these normalized matched pairs

This is not a global lower bound on circuit witnesses. It is sharp within the compact \(k=4\) two-direction matched-pair construction with one base response pair, both odd-support pairs present on every rail, and any nonnegative balanced increments. We also allow the actual multiplicity at the base column \(h\) to be zero.

Write \(a_i,b_i\) for the signed multiplicity differences on the two surviving pairs of rail \(i\); their absolute values are positive, unequal, and matched between the two rails for each direction. For an even code either all four total rail multiplicities are odd or all are even, because the quotient rail labels form a circuit. The all-odd case is impossible: reduce the product of the rail difference polynomials in the group algebra of \(K/\langle h\rangle\) modulo two. Each factor becomes a single monomial at the unique odd-difference address, and their product becomes the monomial at \(b\), since the constant amplitude in the original product is odd. Thus XOR of the columns with odd multiplicity has nonzero base-quotient component \(b\); balanced base pairs and the zero pair cannot cancel it.

In the all-even case the least difference profile on a rail has absolute values \(3,1\), costing \(4+3+1=8\) sites. The next possible profile costs at least two more sites per rail, hence at least four more sites in its matched pair. A witness below 40 therefore has the \(3,1\) profile throughout. Normalize each strong address to \(c_i\) and the weak address to \(c_i+w\); swapping the names of the two rails in a matched pair and changing the lifts by \(h\) leaves the same comparison up to linear coordinates and possibly exchanging the two charts. Changes of the \(c_i\) having the same quotient sum are also linear, so the above anchors suffice for this profile.

With no balanced increments there are 36 sites before adding the base coordinate \(h\), which must have even multiplicity. With one increment of a whole nonzero pair there are 38 sites before adding \(h\), which must have odd multiplicity. Fewer than 40 sites therefore leave only the unincremented case (\(36,38\) sites) and the ten single-pair increments (\(39\) sites). The unincremented case and all ten incremented cases have explicit \(h\)-fixing linear equivalences found by the finite basis-extension replay below. Adding two balanced increments and leaving \(h\) absent gives the displayed length-40 pair. Adding zero columns, if desired, never changes equivalence and cannot shorten the example.

## Exact replay

The first block checks every named one-mark ledger, minimum weight, parity, and the two-mark certificate. The second verifies the claimed finite optimality cases by extending an \(h\)-fixing linear map a basis vector at a time; it checks multiplicity at every vector of the growing span.

```js
const k=4,N=8,h=1,u=1,v=2,b=3;
const dot=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const C=[0,0,b,0],D=[u,u,v,v],L=[1,1,1,1];
const rail=i=>(i<k-1?(1<<i):((1<<(k-1))-1))*N;
const m=(i,x)=>{
 const q=x>>1,e=(x&1)?-1:1;
 if(i<0)return q===b||x===0?0:x===1?2:1;
 if(q===(b^C[i])||q===(b^C[i]^D[i]))return 0;
 const f=L[i]*(3*+(q===C[i])+(i%2?-1:1)*+(q===(C[i]^D[i])));
 return 1+Math.max(0,e*f);
};
const types=Array.from({length:k+1},(_,j)=>j-1).flatMap(i=>Array.from({length:N},(_,q)=>({i,q,n:m(i,q),v:i<0?q:rail(i)^q}))).filter(p=>p.n);
const R=N<<(k-1);
const columns=[[2,3,4,5,8,8,8,8,8,9,9,10,10,11,16,16,16,16,17,18,19,19,34,34,34,35,35,38,38,38,38,39,56,56,56,56,57,60,61,61],[2,3,4,5,8,8,8,8,8,9,9,10,10,11,16,16,16,16,17,18,19,19,34,34,34,35,35,38,38,38,38,39,57,57,57,57,56,61,60,60]];
const code=columns.map(A=>Array.from({length:R},(_,u)=>{const s=A.map(v=>dot(u&v));return {s,w:s.reduce((a,b)=>a+b)};}));
const led=(C,I)=>C.filter(w=>I.every(i=>!w.s[i])).map(w=>w.w).sort((a,b)=>a-b).join();
const pairs=C=>{const t={};for(let i=0;i<C[0].s.length;i++)for(let j=i+1;j<C[0].s.length;j++){const x=led(C,[i,j]);t[x]=(t[x]??0)+1;}return t;};
const A=pairs(code[0]),B=pairs(code[1]);
const differences=[...new Set([...Object.keys(A),...Object.keys(B)])].filter(x=>(A[x]??0)!==(B[x]??0)).map(x=>[x,A[x]??0,B[x]??0]);
if(columns[0].length!==40||code.some(C=>C.some(w=>w.w%2)||
 Math.min(...C.slice(1).map(w=>w.w))!==10))throw Error('invalid dependency codes');
if(led(code[0],[])!==led(code[1],[])||columns[0].some((_,i)=>led(code[0],[i])!==led(code[1],[i])))throw Error('one mark');
const witness='0,10,12,14,16,18,18,18,18,20,20,20,20,22,22,24';
if(A[witness]!==9||B[witness]!==14||differences.length!==107)throw Error('two-mark certificate');

```

```js
const k=4,N=8,h=1,u=1,v=2,b=3;
const dot=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const C=[0,0,b,0],D=[u,u,v,v],L=[1,1,1,1];
const rail=i=>(i<k-1?(1<<i):((1<<(k-1))-1))*N;
const m=(i,x)=>{
 const q=x>>1,e=(x&1)?-1:1;
 if(i<0)return q===b||x===0?0:x===1?2:1;
 if(q===(b^C[i])||q===(b^C[i]^D[i]))return 0;
 const f=L[i]*(3*+(q===C[i])+(i%2?-1:1)*+(q===(C[i]^D[i])));
 return 1+Math.max(0,e*f);
};
const types=Array.from({length:k+1},(_,j)=>j-1).flatMap(i=>Array.from({length:N},(_,q)=>({i,q,n:m(i,q),v:i<0?q:rail(i)^q}))).filter(p=>p.n);
const R=N<<(k-1);
const columns=[false,true].map(o=>types.flatMap(p=>Array(p.n).fill(p.v^(o&&p.i===k-1?h:0))));

function equiv(A,B){
 const W=A=>{const a=Array(64).fill(0);for(const x of A)a[x]++;return a;},a=W(A),b=W(B);
 const candidates=Array.from({length:64},(_,i)=>Array.from({length:63},(_,j)=>j+1).filter(j=>a[i]===b[j]));
 const basis=[1],S=[0,1],global=new Set(S);
 for(let d=1;d<6;d++){
  const xs=Array.from({length:63},(_,i)=>i+1).filter(i=>!global.has(i));
  xs.sort((x,y)=>{const Q=z=>S.reduce((s,u)=>s+(a[u^z]?6-a[u^z]:-3),0)+5*(a[z]>0);return Q(y)-Q(x);});
  const x=xs[0];basis.push(x);const old=[...S];for(const v of old){S.push(v^x);global.add(v^x);}
 }
 let tested=0;
 function rec(T){
  if(T.length===64){tested++;return T;}
  const x=S[T.length],n=T.length,has=new Set(T);
  for(const y of candidates[x])if(!has.has(y)&&T.every((u,j)=>a[S[n+j]]===b[u^y])){
    const out=rec(T.concat(T.map(u=>u^y)));if(out)return out;
  }
  return null;
 }
 if(a[1]!==b[1])return null;const map=rec([0,1]);
 return map?Array.from({length:64},(_,i)=>map[S.indexOf(i)]):null;
}
const supports=[...new Set(types.map(p=>p.v&~1))].filter(x=>x!==0);
const raw=columns[0].filter(v=>v!==1);
const tgt=A=>A.map(v=>(v&~7)===56?v^1:v);
if(!equiv(raw,tgt(raw))||!equiv([...raw,1,1],tgt([...raw,1,1])))throw Error('base profile');
if(supports.length!==10)throw Error('wrong support count');
for(const v of supports){
 const A=[...raw,1,v,v^1];
 if(!equiv(A,tgt(A)))throw Error('single balanced increment');
}

```
