# Four second-carry masks on one depth-seven key: admissible span 90

The [three-mask prime minimum 64](https://github.com/eliottcassidy2000/math/blob/46e34d0f441b46db3451e298d947de006eb8943e/research/erdos-gilbreath-three-masks-one-ledger-sharp-span64.md) does not extend immediately to a fourth mask. The global minimum is at least **90** for four actual consecutive-prime windows on one key; **90 is sharp for admissible shapes**, and would be sharp for actual windows under Dickson. This complements [Lagrange's all-eight admissible fiber of span 204](https://github.com/eliottcassidy2000/math/commit/4932a5645).

## Extremizers that the current apex cannot distinguish

Each of the following two shape banks has the four masks 1,2,4,7 in order, and all eight half-gap apices are exactly 1.

```text
0,2,12,14,36,56,80,84,90
0,2,12,30,36,56,80,84,90
0,2,12,14,20,56,80,84,90
0,18,28,30,36,40,64,84,90

0,4,22,24,46,54,76,82,90
0,4,22,40,46,54,60,66,90
0,4,6,40,46,54,76,82,90
0,4,6,24,46,54,60,66,90
```

Within a bank the offset word modulo 16 is fixed. The three shared lower residues (L mod 16, S0 mod 8, S1 mod 4) are (1,2,1) in the first bank and (3,7,2) in the second. The masks form an affine plane: its direction space is the even-weight subspace in three bits, and its translate is the odd-weight coset. Thus neither the lower data nor the exact apex distinguishes these four possibilities in these shape banks.

## Proof of sharpness in the shape model

The three-prime wheel 3,5,7 covers all potential nine-site shapes except the small starts already handled in the minimum-64 proof. Indeed these are the only odd primes at most nine, so nine sites automatically omit a residue at every larger prime. In each even span 64 through 88 the census below finds no four-mask key. Smaller spans and exceptional starts are excluded by the three-mask proof. There are precisely nine four-mask keys at 90 in normalized offset coordinates and no keys with five masks. The two banks above verify attainment even with the apex fixed at 1.

To pass from a shape to a consecutive-prime window conditionally, choose for each of 3,5,7 an allowed starting class, and choose the same odd starting class modulo 16 for each shape. For every unselected even site, assign a different auxiliary prime larger than 90 and force it to divide that site's value. The CRT selects one progression per shape. None of the resulting nine linear forms is blocked: at auxiliary primes the corresponding chosen-site offsets differ from the assigned hole, and outside the fixed modulus no prime can be covered by nine offsets except the small primes already treated. Dickson's conjecture would therefore realize each bank on actual consecutive primes. The lower bound is unconditional; no full prime witness bank is claimed.

```js
function F(A){const row=A.slice(1).map((v,j)=>(v-A[j])/2);const L=row.reduce((s,x,i)=>s+x*[-1,7,-21,35,-35,21,-7,1][i],0);const S=[0,0,0],Q=[];for(let n=6;n>=0;n--)for(let j=0,c=1;j<=n;j++){let d=row[j+1]-row[j],k=c,v=0;row[j]=Math.abs(d);while(k%2===0){k/=2;v++}const a=Math.max(0,-d);S[v]+=(-1)**(n-j)*k*a;if(v===2)Q.push(a);c=c*(n-j)/(j+1);}return [L,S,Q.reduce((x,v,i)=>x+((v&1)<<i),0),row[0]]}
const banks=[[[0,2,12,14,36,56,80,84,90],[0,2,12,30,36,56,80,84,90],[0,2,12,14,20,56,80,84,90],[0,18,28,30,36,40,64,84,90]],[[0,4,22,24,46,54,76,82,90],[0,4,22,40,46,54,60,66,90],[0,4,6,40,46,54,76,82,90],[0,4,6,24,46,54,60,66,90]]];
function admits(A){return [3,5,7].every(p=>new Set(A.map(x=>x%p)).size<p);}
const key=A=>{const [L,S]=F(A);return A.map(x=>x&15).join(',')+':'+[L&15,S[0]&7,S[1]&3].join(',');}
for(const B of banks)for(let j=0;j<4;j++){
 const A=B[j],f=F(A);
 if(!admits(A)||key(A)!==key(B[0])||f[2]!==[1,2,4,7][j]||f[3]!==1)throw Error('bank');
}
const counts=[25156,78314,56426,84408,182942,109400,139348,330470,294448,247020,702395,421614,431074,1542522];
const bits=n=>{let c=0;while(n){n&=n-1;c++;}return c;};
for(let s=64;s<=90;s+=2){
 const R=[0], G=new Map();let count=0;
 function walk(j,a,b,c,k){
  if(R.length===8){
   R.push(s);const [L,S,m]=F(R);R.pop();
   const K=k*512+(L&15)*32+(S[0]&7)*4+(S[1]&3);
   G.set(K,(G.get(K)||0)|(1<<m));count++;
   return;
  }
  for(let x=j;x<=s-2*(8-R.length);x+=2){
   const A=a|(1<<(x%3)),B=b|(1<<(x%5)),C=c|(1<<(x%7));
   if(A===7||B===31||C===127)continue;
   R.push(x);walk(x+2,A,B,C,k*8+((x>>1)&7));R.pop();
  }
 }
 walk(2,1|1<<(s%3),1|1<<(s%5),1|1<<(s%7),0);
 const high=[...G.values()].map(bits).filter(n=>n>=4);
 if(count!==counts[(s-64)/2]||high.length!==(s===90?9:0)||high.some(n=>n!==4))throw Error('span '+s);
}
```
