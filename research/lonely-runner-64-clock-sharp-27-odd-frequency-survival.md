# Sharp universal 64-clock floor: 27 surviving odd frequencies

For every odd characteristic and every length-64 antiperiodic sign word, at least **27 of its 32 odd Fourier frequencies survive**. The bound is attained in characteristic **193**. In the half-polynomial convention, let coefficient j be +1 if bit j of the unsigned mask `0x08416231` is set, and −1 otherwise. Its primitive roots of vanishing over F_193 are exactly 11, 13, 20, 39 and 99. Equivalently the low and high 16-bit words are 25137 and 2113, respectively. This is a finite modular spectrum result, not a claim about the continuous Lonely Runner margin.

## From all primes to two finite screens

Use the [2-adic determinant tax and characteristic screen](https://github.com/eliottcassidy2000/math/blob/6652473d11bdb8f26295b9e0f68aed20b4237755/research/lonely-runner-characteristic-31-exact-four-frequency-loss.md). After the factor 2^31, the odd norm budget is 2^49. Lost roots occur in batches of ord_64(p). The small-prime screen and sharp four-loss calculation at 31 leave all p<71 with at most four losses. For p≥71, eight losses exceed the budget, and seven would require order one, where even the first split prime 193 has 193^7>2^49. Six losses therefore require order one or two and p^6≤2^49. The remaining primes are 97,127,191,193,223,257. [Characteristic 97](https://github.com/eliottcassidy2000/math/blob/068758a351e65ed47dbeb55b007065cc1c00a1b0/research/lonely-runner-dyadic-singleton-stable-loss-distribution.md) has exact worst loss two short fibers at base 32, hence four roots at 64. The new screens give the following:

| Characteristic | Frobenius orbit size | Screen result |
|---:|---:|---|
| 127,191,223 | 2 | no triple of quadratic factors, 35 triple orbits each |
| 193 | 1 | exact maximum five, 155 triple orbits |
| 257 | 1 | exact maximum four, 155 triple orbits |

No screen involving larger split primes is needed after these exclusions: they can lose at most five by the same norm cap. The p=31 four-loss value also has a separate complete, nonsymmetry-reduced replay, and the explicit mask `0x004e47f9` vanishes exactly on the two quadratic factors x²−3x−1 and x²−5x−1.

## Exact method

For each chosen triple split the polynomial at degree 16. Store the left signed remainder tuple and match it to the negative right remainder tuple. All digits fit within exact binary64 integer arithmetic; the quadratic tuple uses three 16-bit slots, and the split tuple uses three base-p slots. Normalize the degree-zero sign to +1 by global sign. Unit substitutions of x in F_p[x]/(x^32+1) permute primitive roots and act as signed coefficient permutations. They preserve the count of zero roots, so we only need one representative per triple under x→x^5 and x→x^−1. For the quadratic cases powers of 5 alone act transitively on all sixteen quadratic factors, and give 35 triple orbits. For the split cases include inversion and obtain 155 triple orbits. A mask with at least three zero roots admits a representative matched triple after one of these substitutions; check all other roots on each matching mask. The split search keeps *all* half-mask collisions, not just one per remainder tuple. The quadratic search only asks for existence, hence one per tuple suffices there.

Exact search receipt: 44,768 matched (canonical triple, normalized mask) records at 193, and 20,224 at 257. These are not the counts of distinct sign words before taking symmetries.

## Replay (Node.js)

```js
function quad(P){
const p=P,L=65536,n=p%64===31?-1:1;
const norm=x=>((x%p)+p)%p;
const fac=[];
for(let c=0;c<p;c++){
 const a=new Int16Array(32),b=new Int16Array(32);a[0]=1;b[1]=1;
 for(let j=2;j<32;j++){a[j]=norm(-n*b[j-1]);b[j]=(a[j-1]+c*b[j-1])%p;}
 if((-n*b[31]+a[0])%p || (a[31]+c*b[31])%p)continue;
 function bank(off,sgn){
  let s=0,t=0;for(let i=0;i<16;i++){s-=a[off+i];t-=b[off+i];}
  const u=new Int16Array(L),v=new Int16Array(L),w=new Uint16Array(L);
  u[0]=norm(sgn*s);v[0]=norm(sgn*t);w[0]=u[0]+256*v[0];
  for(let m=1;m<L;m++){const bit=m&-m,j=31-Math.clz32(bit)+off,k=m^bit;u[m]=norm(u[k]+2*sgn*a[j]);v[m]=norm(v[k]+2*sgn*b[j]);w[m]=u[m]+256*v[m];}
  return w;
 }
 fac.push({c,A:bank(0,1),B:bank(16,-1)});
}
if(fac.length!==16)throw Error(fac.length);
let winner=null,tests=0;
function scan(k){
 let found=null,counts=0;
 function visit(ix,At,Bt){
  if(ix.length===k){
   let cs=ix.map(x=>fac[x].c), base=cs.join(',');
 for(let r=1;r<16;r++){cs=cs.map(c=>{let a=2,b=c;for(let k=2;k<=5;k++)[a,b]=[b,norm(c*b-n*a)];return b}).sort((a,b)=>a-b);if(cs.join(',')<base)return;}
 tests++;
   const m=new Map();
   for(let i=1;i<L;i+=2)m.set(At[i],i);
   for(let j=0;j<L;j++){const i=m.get(Bt[j]);if(i!==undefined){counts++;if(!found)found={c:ix.map(x=>fac[x].c),i,j};}}
   return;
  }
  for(let q=ix.length?ix.at(-1)+1:0;q<=fac.length+ix.length-k;q++){
   const F=fac[q],A=new Float64Array(L),B=new Float64Array(L);
   const M=65536**ix.length;
   for(let j=0;j<L;j++){A[j]=At[j]+M*F.A[j];B[j]=Bt[j]+M*F.B[j];}
   visit([...ix,q],A,B);
  }
 }
 visit([],new Float64Array(L),new Float64Array(L));
 return {found,counts,tests};
}

return scan(3);
}
function split(p){
const N=65536, J=[],M=p*p;const pow=(a,n)=>{let r=1;while(n--)r=r*a%p;return r};
const norm=x=>((x%p)+p)%p;
for(let a=1;a<p;a++)if(pow(a,32)===p-1)J.push(a);
if(J.length!==32)throw Error("roots");
const perm=J.map(a=>[J.indexOf(pow(a,5)),J.indexOf(pow(a,63))]);
const enc=j=>j.slice().sort((a,b)=>a-b).reduce((r,a)=>32*r+a,0);
const d=J.map(a=>Array.from({length:32},(_,j)=>pow(a,j)));
function bank(ds,off,sign){
 let s=0;for(let i=0;i<16;i++)s-=ds[i+off];
 const x=new Uint16Array(N);x[0]=norm(sign*s);
 for(let m=1;m<N;m++){const bit=m&-m,j=31-Math.clz32(bit);x[m]=norm(x[m^bit]+2*sign*ds[off+j]);}
 return x;
}
const A=d.map(c=>bank(c,0,1)),B=d.map(c=>bank(c,16,-1));
let cases=0,hits=0,best=0,witness=null;
for(let a=0;a<32;a++)for(let b=a+1;b<32;b++)for(let c=b+1;c<32;c++){
 const q=[a,b,c],base=enc(q);
 let ix=q,ok=true;
 for(let i=0;i<16&&ok;i++){
  if(enc(ix)<base||enc(ix.map(x=>perm[x][1]))<base)ok=false;
  ix=ix.map(x=>perm[x][0]);
 }
 if(!ok)continue;
 cases++;
 const seen=new Map(),next=new Int32Array(N);
 for(let i=1;i<N;i+=2){const h=A[a][i]+p*A[b][i]+M*A[c][i];next[i]=seen.get(h)||0;seen.set(h,i);}
 for(let j=0;j<N;j++){
 let i=seen.get(B[a][j]+p*B[b][j]+M*B[c][j])||0;
 while(i){hits++;let z=[];for(let r=0;r<32;r++)if(A[r][i]===B[r][j])z.push(J[r]);if(z.length>best){best=z.length;witness={i,j,z};}i=next[i];}
 }
}
return {p,cases,hits,best,witness};
}
for(const p of [31,127,191,223]){const r=quad(p);if(r.found||r.tests!==35)throw Error(JSON.stringify(r));console.log(p,r);}
const a=split(193),b=split(257);
if(a.cases!==155||a.hits!==44768||a.best!==5||b.cases!==155||b.hits!==20224||b.best!==4)throw Error(JSON.stringify([a,b]));
const roots=[];
for(let r=1;r<193;r++){
 let R=1,v=0;
 for(let j=0;j<32;j++){v=(v+R*((0x08416231>>>j)&1?1:-1))%193;R=R*r%193;}
 if(R===192&&v===0)roots.push(r);
}
if(roots.join()!=="11,13,20,39,99")throw Error(roots);
console.log(a,b,roots);
```
