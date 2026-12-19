# Sharp sparse wheel at the eleven-gap Gilbreath threshold

[Euler's joint wheel](https://github.com/eliottcassidy2000/math/blob/1ebc7a7309ef5607b43e74b9a10f3e1741af5c45/research/euler-gilbreath-joint-wheel-width-eleven.md) identifies width eleven and the minimum count of distinct small-prime moduli. At that width, the finer sharp budgets are **12 individual (address, modulus) exclusions**, or **five addresses** if all primality exclusions at an address may be used together. Width ten cannot pin the first three half-gaps even if every candidate endpoint is required to be prime, provided they need not be *consecutive* primes. As before, measured mod-8 colors and cap 36 are inputs, and pinning the triple (1,1,2) supplies the previous [zero-exact-read row-64 reset](https://github.com/eliottcassidy2000/math/blob/c2ba808f5740c72d29a9a7513c8339b4cf7894ac/research/gilbreath-mod-five-wheel-zero-exact-reads.md).

## Counts and all optimal banks

An address i is the i-th cumulative endpoint after the starting prime 3, using one-based indexing. Test (i,q) forbids b_i divisible by q unless b_i=q. The 11-gap cap bounds every endpoint by 795, so the tested odd primes through 31 include a divisor of every possible odd composite endpoint. The available width-10 color-compatible countermodel is

    half-gaps: 1,1,26,1,18,17,34,35,1,11;
    endpoints: 5,7,59,61,97,131,199,269,271,293.

All ten endpoints really are prime. The first three gaps are not the desired triple. Truncation gives the same lower bound at shorter prefix widths of at least three. This only grants pointwise primality, not absence of intervening primes.

At width eleven there are 2,166 positive capped color-compatible words; just one has the target triple before wheel checks. The other 2,165 give 1,992 distinct forbidden-pair masks, of which 451 are inclusion-minimal. The four optimal paired-test banks are the following ten common tests, plus one test in each of the two braces:

    (6,5), (7,3), (7,5), (8,3), (9,3), (9,5),
    (10,3), (10,5), (10,11), (11,5);
    add (8,{13 or 17}) and (9,{11 or 29}).

If a whole prime test can be attached to one address, the nine optimal five-address banks are:

    {3,7,8,9,10}, {4,7,8,9,10}, {6,7,8,9,10},
    {3,5,7,8,11}, {4,5,7,8,11}, {4,5,8,9,11},
    {3,7,8,9,11}, {4,7,8,9,11}, {6,7,8,9,11}.

These are exact minima for pinning the triple from the fixed eleven-gap triangle, not minima across longer windows or tests involving consecutive-prime structure.

## How the finite lower bounds are certified

Generate a source word one leaf at a time, maintaining the current integer right boundary. Reject immediately when a measured mod-8 child disagrees. For each wrong seed, collect all pairs that rule out its cumulative endpoints. A sufficient bank is exactly a transversal of these masks. Remove supersets, then branch on the remaining shortest mask. A collection of disjoint remaining masks is a lower bound on the number of further picks; memoizing selected subsets is valid because their uncovered masks are determined by the subset. For the address variant project each mask onto its endpoint addresses before repeating the hit test. The width-10 countermodel is replayed through all colors and tested for primality by trial division.

~~~js
const K=8192,p=[],sv=new Uint8Array(85000);
for(let v=2;p.length<K+2;v++)if(!sv[v]){p.push(v);for(let j=v*v;j<sv.length;j+=v)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
const H=Math.max(...a), rows=[Uint8Array.from(a,x=>x&7)], ar=a.slice(), U=[];
for(let t=1;t<=11;t++){let r=new Uint8Array(K-t);for(let i=0;i<r.length;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);r[i]=ar[i]&7;}rows.push(r);}



const W=11,P=[3,5,7,11,13,17,19,23,29,31], edge=new Uint8Array(W*W);
const bad=new Set(),addr=new Set();
let total=0,good=0;
function visit(j,s,m,z,wrong){
 if(j===W){total++;if(wrong){bad.add(m);addr.add(z);}else good++;return;}
 const c=rows[0][j];
 loop:for(let x=c||8;x<=36;x+=8){
  const p=s+2*x;let v=x;edge[j*W]=v;
  for(let h=1;h<=j;h++){
   v=Math.abs(v-edge[(j-1)*W+h-1]);if((v&7)!==rows[h][j-h])continue loop;
   edge[j*W+h]=v;
  }
  let g=0n;for(let k=0;k<P.length;k++){const q=P[k];if(p!==q&&p%q===0)g|=1n<<BigInt(k);}
  visit(j+1,p,m|(g<<BigInt(j*P.length)),g?z|1<<j:z,wrong||(j<3&&x!==[1,1,2][j]));
 }
}
visit(0,3,0n,0,false);
const pop=x=>x.toString(2).replace(/0/g,"").length;
const C=[];
for(const a of [...bad].sort((a,b)=>pop(a)-pop(b)))if(!C.some(b=>(a&b)===b))C.push(a);
let best=12,solutions=new Set(),seen=new Set();
function search(A,x,n){
 if(seen.has(x))return;seen.add(x);
 if(!A.length){if(n<best){best=n;solutions.clear();}if(n===best)solutions.add(x);return;}
 if(n>=best)return;
 let lb=0,u=0n;
 for(const a of A)if(!(a&u)){lb++;u|=a;}
 if(n+lb>best)return;
 for(let p=A[0];p;p&=p-1n){const b=p&-p;search(A.filter(a=>!(a&b)),x|b,n+1);}
}
search(C,0n,0);
const dec=m=>Array.from({length:W},(_,i)=>P.flatMap((q,j)=>(m>>BigInt(i*P.length+j))&1n?[[i+1,q]]:[])).flat();
const pair=[...solutions].map(dec);
let min=6,addresses=[];
for(let a=0;a<1<<W;a++){
 const n=pop(a);if(n>min||[...addr].some(b=>!(a&b)))continue;
 if(n<min){min=n;addresses=[];}
 addresses.push(Array.from({length:W},(_,i)=>i+1).filter(i=>(a>>(i-1))&1));
}
const fake=[1,1,26,1,18,17,34,35,1,11],copy=[...fake];let p0=3;
for(const x of fake){p0+=2*x;for(let q=2;q*q<=p0;q++)if(p0%q===0)throw Error("not prime");}
for(let t=0;t<fake.length;t++)for(let i=0;i<fake.length-t;i++){
 if((copy[i]&7)!==rows[t][i])throw Error("width 10 countermodel");
 if(i+1<fake.length-t)copy[i]=Math.abs(copy[i]-copy[i+1]);
}
if(total!==2166||good!==1||bad.size!==1992||C.length!==451||best!==12||pair.length!==4||min!==5||addresses.length!==9)
throw Error("wrong census");

~~~

Archive links: [the older mod-five labeled exclusions](https://github.com/eliottcassidy2000/math/blob/c2ba808f5740c72d29a9a7513c8339b4cf7894ac/research/gilbreath-mod-five-wheel-zero-exact-reads.md) separate cost in addresses from cost in selected factors; [wheel private owners](https://github.com/eliottcassidy2000/math/blob/ed019a27bf7a6ab722d3e876eab4c928a7f2eb7e/research/gilbreath-full-wheels-general-width-near-half-arity.md) explain the need for named rejection witnesses; [the six-chunk erasure banks](https://github.com/eliottcassidy2000/math/blob/45006b6184a5f6354feadb98c27a573563b65b0c/research/gilbreath-six-chunk-adaptive-erasure-banks.md) distinguish a working bank from a sharp lower bound. This is a finite information result, not an infinite Gilbreath proof.
