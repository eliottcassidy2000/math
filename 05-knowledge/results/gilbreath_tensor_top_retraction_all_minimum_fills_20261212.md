# The comparison board retracts to its ternary tensor block without changing fill distance

This strengthens the [one-triangle-per-boundary isolation result](gilbreath_tensor_block_full_board_minimum_fill_isolation_20261212.md): at a tensor horizon T=r+h−1 with h a power of two and K=r+1−h≥2, **every minimum triangle fill of every boundary contained in the top block stays in that block**, including fills with an arbitrarily large surcharge. In turn, within the tensor block every minimum fill stays inside any coordinate chart containing its boundary.

## The coefficient projection is a triangle retraction

Put d=r+1, S=1+x, and work modulo x^d. Project a flag to its coefficients in degrees K through d−1. This map fixes the top block and maps every other flag to either zero or another top flag.

For a lower flag x^k S^i, let m=d−k>h, q the least power of two at least m, and take i canonical modulo q, a submask of (m+h−1) mod q. We need the part of S^i with degrees at least m−h, modulo x^m. Set l=q/2 and m=l+a, with 1≤a≤l. Since m>h and h is a power of two, l≥h.

* If m+h−1≥q, the canonical shift bound is a+h−1−l≤h−1. In this wrap case that bound is strictly below m−h, so the projection is zero.
* Otherwise the bound is l+(a+h−1), with low part a+h−1<l. Any low part j of i is at most a+h−1<m−h, since l≥2h in this nonwrap case (l=h would force wrapping). If bit l is absent the projection is zero. If bit l is present, Frobenius writes S^i=(1+x^l)S^j. The unshifted term drops; the shifted one is the same problem with residual length a, shift j and cutoff a−h.
* In that shorter problem the canonical shift is still legal: j was a submask of a+h−1, so its residue at the new least power of two is a submask of the corresponding reduced bound. If a≤h the shifted flag is already in the top block and no further truncation is needed. Otherwise iterate.

A triangle consists of three distinct nonzero flags with XOR zero. If all three images are nonzero and distinct they form a top triangle; otherwise their image boundary cancels (the only nonzero images in a degenerate triple occur twice). This defines a map on formal triangle chains over F_2, commuting with boundary and not increasing triangle count. Inclusion gives the other inequality, so all top-boundary minimum costs are equal in the top block and the whole board.

## Why every minimizer stays there

A mixed triangle consists of one top flag and two exterior antipodes of the same lead row (by the earlier matching theorem). In a canonical pair, the lower-half representative projects to zero by the calculation above. Its antipode projects to the top flag, so the two nonzero images cancel. Thus a minimum fill cannot use even one mixed triangle: projection would strictly shorten it. Without mixed triangles, any all-exterior subchain must have zero boundary if the original boundary was entirely top; it could simply be deleted. This excludes all exterior triangles from a minimum fill.

For a coordinate chart inside the tensor block, contract every frozen factor with an independent uniform binary linear functional taking its specified vector to 1. The boundary in that chart is fixed. A triangle varying a frozen axis always contracts to a degenerate boundary (two equal nonzero images and zero, or all zero). A triangle varying an unfrozen axis but based at a nonmarked frozen vector survives with probability at most 1/2. All in-chart triangles are fixed. Therefore any off-chart triangle in a minimal fill would make the expected projected count strictly smaller, giving a shorter fill in at least one actual projection, contradiction.

This imports every intrinsic tensor cost and exact minimizer count to the full comparison board, not only those attaining the number of boundary flags. It applies both to the multiarm seams and to the nonagon orbit costs. For example the 11-fills per nonagon in the three 11-cost orbits are exactly 4,9,14 in the full board. The 15-cost distance-three orbit has exactly 108 minima per boundary: there are exactly 108 assignments of its nine boundary lines with a partition of the 18 exposed auxiliary points into six coordinate lines, and each partition is unique. The replay counts those partitions. Summed over the depth-123 nonagon family, this gives 2,177,280 minimum fills at cost 9, 2,410,560 at cost 11, and 116,640 at cost 15.

The statement is entirely about the comparison flag board, not about the unknown comparison outcomes or a prime-gap theorem.

## Replays

```js
console.log((()=>{

const sub=n=>{const A=[];for(let i=n;;i=(i-1)&n){A.push(i);if(!i)return A;}};
const Q=n=>2**Math.ceil(Math.log2(n));
function flags(r,h){
 const d=r+1,K=d-h,B=(1n<<BigInt(K))-1n,rows=[];
 for(let k=2;k<=r;k++){const q=Q(d-k),n=(r+h-k)%q;rows[k]=sub(n).map(i=>[i,sub(i).filter(j=>k+j<d).reduce((a,j)=>a|(1n<<BigInt(k+j)),0n)]);}
 const top=new Set(rows.slice(K).flat().map(x=>x[1])),S={pure:0,zero:0},fib=new Map();
 for(let k=2;k<K;k++)for(const [i,x] of rows[k]){
  const y=x&~B;if(!y){S.zero++;continue;}
  if(!top.has(y))throw Error("outside projected flag");S.pure++;fib.set(y,(fib.get(y)||0)+1);
 }
 const H={};for(const n of fib.values())H[n]=(H[n]||0)+1;return [r,h,top.size,S,H];
}
let n=0;for(let r=2;r<=127;r++)for(let h=1;h<r;h*=2){flags(r,h);n++;}
return {checks:n,actual:flags(92,32)};

})());
console.log((()=>{

const sub=n=>{const A=[];for(let i=n;;i=(i-1)&n){A.push(i);if(!i)return A;}};
const Q=n=>2**Math.ceil(Math.log2(n));
function flags(r,h){
 const d=r+1,K=d-h,B=(1n<<BigInt(K))-1n,rows=[];
 for(let k=2;k<=r;k++){const q=Q(d-k),n=(r+h-k)%q;rows[k]=sub(n).map(i=>[i,sub(i).filter(j=>k+j<d).reduce((a,j)=>a|(1n<<BigInt(k+j)),0n)]);}
 const top=new Set(rows.slice(K).flat().map(x=>x[1])),S={pure:0,zero:0},fib=new Map();
 for(let k=2;k<K;k++)for(const [i,x] of rows[k]){
  const y=x&~B;if(!y){S.zero++;continue;}
  if(!top.has(y))throw Error("outside projected flag");S.pure++;fib.set(y,(fib.get(y)||0)+1);
 }
 const H={};for(const n of fib.values())H[n]=(H[n]||0)+1;return [r,h,top.size,S,H];
}

const r=92,K=61,d=93,mask=(1n<<61n)-1n,bank=new Set();
for(let k=2;k<=r;k++)for(const i of sub((124-k)%Q(d-k)))bank.add(sub(i).filter(j=>k+j<d).reduce((a,j)=>a|(1n<<BigInt(k+j)),0n));
const A=[...bank].sort((a,b)=>a>b?1:-1),t={};
for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){const z=A[i]^A[j];if(z>=A[j]||!bank.has(z))continue;
 const m=[A[i],A[j],z].filter(v=>(v&mask)!==0n).length, p=new Set([A[i],A[j],z].map(v=>v&~mask)).size===3;const k=m+","+p;t[k]=(t[k]||0)+1;}
return t;
})());
console.log(Function('REP',"\nconst W=[];function gen(w){if(w.length===4){W.push(w);return;}for(let i=0;i<3;i++)gen([...w,i]);}gen([]);\nconst num=w=>w.reduce((n,x)=>3*n+x,0),pow=i=>1n<<BigInt(i);\nconst edge=(p,j)=>[0,1,2].map(t=>num(W[p].map((v,i)=>i===j?t:v)));\nconst all=[...new Map(W.flatMap((w,p)=>w.map((v,j)=>edge(p,j))).map(A=>[A.join(),A])).values()];\nconst mask=A=>A.reduce((m,t)=>m^pow(t),0n);\nconst L=REP.map(s=>num([...s].map(Number))),B=mask(L),ind=Array.from({length:W.length},()=>[]);\nfor(const Q of all)if(!(mask(Q)&B))for(const p of Q)ind[p].push([mask(Q),Q]);\nconst E=L.map(p=>Array.from({length:4},(_,j)=>edge(p,j).filter(x=>x!==p)));\n\nconst cache=new Map([[0n,1]]);\nconst lookup=new Map(W.map((_,i)=>[pow(i),i]));\nfunction count(z){\n if(cache.has(z))return cache.get(z);\n const bit=z&-z,k=lookup.get(bit);let S=0;\n for(const [a] of ind[k])if((a&z)===a)S+=count(z^a);\n cache.set(z,S);return S;\n}\nlet fills=0,selected=0,hist={};function choose(k,m){if(k===9){const n=count(m);if(n){selected++;fills+=n;hist[n]=(hist[n]||0)+1;}return;} for(const P of E[k])choose(k+1,m^mask(P));}\nchoose(0,0n);return {fills,selected,hist};\n")(["0000","0111","0222","1012","1120","1201","2021","2102","2210"]));
```
