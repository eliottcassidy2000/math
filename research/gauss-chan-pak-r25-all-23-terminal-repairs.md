# All 23 targets of the r=25 one-apex missing run have strong two-apex witnesses

[Neményi's complete one-apex sweep](https://github.com/eliottcassidy2000/math/blob/9a1b8ab1af2d2dee15fe937f2ba0e00b40df50fd/research/nemenyi-chan-pak-one-apex-bimonotone-gap-sweep.md) located a 23-value missing run at N=2^25. All 23 are now repaired by strong tournaments, each formed from a binary chain, one apex and a terminal block of only three or four vertices with one reversed edge. This closes that named run, not the entire r=25 endpoint gap and not unrestricted Chan–Pak.

The targets are H_j=2(2^50+52,087,726+j)+1 for 0≤j≤22. A terminal triangle alone reaches 10 of the 23; every remaining entry admits a four-vertex terminal witness. The [four terminal invariants](https://github.com/eliottcassidy2000/math/blob/d8dce1e6ec9265d0e88d073e49526515b6b8dd52/research/hadamard-chan-pak-terminal-bank-four-invariants.md) give H=α H(b)+β B+d_ε. The [small-scale prefix compiler](https://github.com/eliottcassidy2000/math/blob/8a7c982a1535799f380c63d4e20ad34775bd4515/research/hardy-chan-pak-terminal-bank-prefix-compiler-through-r15.md) used a binary search on the prefix; here a short interval bound avoids that search entirely for fixed signatures.

## Linear candidate bound

Split a chain of width m into a=floor(m/2) prefix bits x and b=m−a suffix bits y. Put A=2^a, B0=2^b. The cross-inversion expansion gives
```
H_total = F(y) + G(y)x + α(H(x)+t),
G(y)=α Z(y)+β B0,
F(y)=α(H(y)−1)+β y+d_(y mod 2),
t=[last(x)=1 and first(y)=0],
```
where Z(y) is the complement of the reversed b-bit suffix. Since 1≤H(x)+t≤A, for a target interval [L,U] we only need the integers
```
ceil((L−F−αA)/G) ≤ x ≤ floor((U−F−α)/G).
```
Intersect with A/2≤x<A. For fixed terminal signature with β>0 and the endpoint-gap widths, G≥β B0, so only O(1) integers need testing per y, even without a monotonicity argument about internal counts. The width bound comes from 2^(m−1)≤B<2^m and 1≤H(word)<2^m. Thus precomputing the scalar H table and scanning costs O(N) arithmetic operations per signature. This is not a complexity claim polynomial in the bit length of a requested Hamilton count.

## Literal witness bank and independent arithmetic verification

Each row j of W is (terminal size, reversed edge endpoints u,v, apex-out mask on the terminal, chain width m, prefix integer x, suffix integer y). Before reversal all edges of the terminal point forward. Chain vertices beat the entire terminal. The binary chain word is x followed by y, with widths floor(m/2) and ceil(m/2), and its ones are beaten by the apex. All masks used are strong: every terminal vertex can reach a vertex beating the apex, which in turn beats the first chain vertex. For the four-vertex span-two terminal the tail vertex is such an exit; the other terminal patterns are strongly connected themselves and have a nonempty exit set. Deleting the apex and one endpoint of the reversed edge leaves a transitive tournament. Neményi's one-apex exclusions therefore certify feedback-vertex number exactly two for every witness.

```js
const W=[[3,0,2,4,48,15436313,135256],[3,0,2,4,49,11180512,5878783],[3,0,2,0,48,12913880,8968337],[3,0,2,6,49,12913880,17936674],[4,0,2,6,47,7718156,8456236],[4,0,3,2,47,5223115,13935088],[4,0,3,4,47,6513305,954718],[4,0,3,14,49,12577642,19237751],[4,0,3,13,48,14489333,11417370],[4,0,3,5,48,8570251,1885166],[4,0,3,9,47,7199911,13152674],[4,0,3,3,47,7652839,11713677],[4,0,3,5,48,9826396,2998907],[4,0,3,4,47,6200953,6432418],[4,0,3,5,48,10199821,9731055],[3,0,2,4,49,8947668,9256958],[3,0,2,4,49,10485971,24446907],[3,0,2,6,50,20971943,15339383],[3,0,2,4,49,8799649,7675054],[3,0,2,4,49,10131486,1090387],[3,0,2,6,50,20262972,2180775],[4,0,2,6,48,8799649,3837527],[4,0,3,4,47,7317676,3883383]];
function count(n,u,v,mask,m,x,y){
 const A=1<<n, memo=new Map();
 function paths(M,first,last){
  if(!M)return 1n;
  const key=M*64+(first+1)*8+(last+1);if(memo.has(key))return memo.get(key);
  let out=0n;
  function visit(left,prev,start){
   if(!left){out+=last<0||last===prev?1n:0n;return;}
   for(let j=0;j<n;j++)if((left>>j&1)&&(start?(first<0||first===j):beats(prev,j)))visit(left^(1<<j),j,false);
  }
  visit(M,0,true);memo.set(key,out);return out;
 }
 function beats(i,j){return (i<j)!==(Math.min(i,j)===u&&Math.max(i,j)===v);}
 const empty=1n,all=A-1;
 let hM=paths(all,-1,-1),start=0n,P=0n,D=0n;
 for(let j=0;j<n;j++)if(mask>>j&1)start+=paths(all,j,-1);
 for(let L=1;L<=all;L++){let R=all^L,np=0n,nv=R?0n:1n;for(let j=0;j<n;j++){if((L>>j&1)&&!(mask>>j&1))np+=paths(L,-1,j);if((R>>j&1)&&(mask>>j&1))nv+=paths(R,j,-1);}
  P+=np*(R?paths(R,-1,-1):1n);D+=np*nv;
 }
 const B=(BigInt(x)<<BigInt(m-(m>>1)))+BigInt(y),w=B.toString(2).padStart(m,"0");
 let H=1n;
 for(let i=0;i<m;i++)if(w[i]==="1")for(let j=i+1;j<m;j++)if(w[j]==="0")H+=2n<<BigInt(Math.max(0,j-i-2));
 return hM*H+P*B+D+(w.at(-1)==="0"?start-hM:0n);
}
for(let j=0;j<W.length;j++){
 const h=count(...W[j]), target=2n*((1n<<50n)+52087726n+BigInt(j))+1n;
 if(h!==target)throw Error("incorrect witness "+j);
}
```
The verifier directly recomputes the terminal path covers and the prefix inversion-weight sum with BigInt, independently of the linear search and its finite-word recurrences. The search needed no terminal larger than four.
