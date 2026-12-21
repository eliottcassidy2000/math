# Four parity bits see the snub-cube mirror; Rule 90 never merges the two clocks

Start with [Riemann's determinant tournament](https://github.com/eliottcassidy2000/math/blob/fde15d12648c93c0ec4225c1935d8e30b7ca335c/research/riemann-snub-cube-triangle-chirality-and-beanstalk-fence.md) on the other 23 vertices at one pole of the 24-point design, and [Heraclitus's two length-23 Rule 90 Golay clocks](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/heraclitus_first_42_rule90_golay_centroid_clock.md). The older general result on uniqueness of the circular order for local orders is due to Brouwer, as discussed by [Babai and Cameron](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v7i1r38/pdf).

## The natural circular read and its exact local horizon

Project to the plane orthogonal to the pole; the determinant sign is exactly the open forward-semicircle relation. For any chosen starting vertex, the outneighbors come first and the inneighbors second. Both intervals lie in open semicircles and their internal arcs are transitive in angular order, so each is intrinsically sorted by its within-interval outdegrees. This recovers the positive circular order up to rotation, without coordinates. In that order the next d_i vertices are precisely the outneighbors of vertex i, where d_i is its outdegree. Thus the degree necklace reconstructs this tournament and its rotations preserving the word are exactly the automorphisms. The converse reverses the necklace and replaces d by 22-d. In parity the latter replacement has no effect.

On the snub-cube fixture the parity necklace is, up to rotation, 10110110100101101110010. The two orientations have the same cyclic block multisets of lengths 1, 2, and 3. At length 4, block 1100 occurs once in this direction and never in the reverse. So four consecutive parity bits are necessary and sufficient **for the full cyclic block-frequency read**; it is not a claim about four arbitrary point queries with unknown start. In particular this coarse read detects the mirror without computing any geometric moments.

## The exact clock after forgetting the origin

Complement the parity word to obtain an even tape w (ten ones). Let S be cyclic shift and P=S+S⁻¹ be Rule 90. On the even tape subspace P is invertible: its kernel on all tapes is the constant tapes, and a nonzero constant on 23 sites is odd. It commutes with reversal R. Therefore no equal-time shift of P^t w can equal P^t Rw, since applying the inverse would contradict the length-four witness.

More strongly, the even tape's least Rule 90 period *after quotienting by shifts* is 2047=23·89. The archive's two reciprocal 11-dimensional constituents have the same scalar action of P, of order 2047, but opposite shift actions. On a pure constituent the necklace period drops to 89. Our tape is mixed: the integer replay checks P^2047 w=w and excludes both prime-divisor candidates 23 and 89 even up to shift. Thus neither one-sided Golay syndrome captures its complete rhythm.

The opposite orientations also lie in disjoint necklace orbits even if their times differ. If P^t w=S^j Rw, commuting P with reversal and shift gives P^(2t)w=w, since R conjugates S^j to S^(-j). The odd exact period forces t=0 mod 2047, which contradicts the mirror witness. This gives two disjoint cycles of 2047 necklaces, not 23 labelings of an 89-clock. This is a transfer of an operator and quotient, not just an equality of numbers: the same two reciprocal components that split the Golay read carry the geometric mirror distinction. It neither characterizes unrestricted spherical designs nor changes the status of 78,557.

## Exact replay

Coordinate intervals and determinant error margin follow Riemann's certificate; all later checks are on exact integers.

```js
const M=10n**6n,a=[266635n,422519n,866247n];
const P=[[0,1,2],[1,2,0],[2,0,1],[0,2,1],[2,1,0],[1,0,2]];
const f=t=>105n*t**6n-105n*t**4n*M**2n+21n*t**2n*M**4n-M**6n;
if(!a.every(x=>f(x-1n)*f(x+1n)<0n))throw Error('brackets');
const A=[];
P.forEach((p,h)=>{for(let k=0;k<8;k++){
 const s=[1,2,4].map(j=>k&j?-1n:1n);
 if((s[0]*s[1]*s[2]===1n)===(h<3))A.push(p.map((j,i)=>s[i]*a[j]));
}});
const det=(x,y,z)=>P.reduce((v,p,h)=>v+(h<3?1n:-1n)*x[p[0]]*y[p[1]]*z[p[2]],0n);
const abs=x=>x<0n?-x:x;
for(let i=1;i<24;i++)for(let j=i+1;j<24;j++)
 if(abs(det(A[0],A[i],A[j]))<=18n*10n**12n)throw Error('sign margin');
const E=A.slice(1).map((v,i)=>A.slice(1).map((w,j)=>i!==j&&det(A[0],v,w)>0n));
const rev=E.map((_,i)=>E.map(row=>row[i]));

function read(M,r){
 const D=M.map(row=>row.filter(Boolean).length);
 const groups=[true,false].map(z=>M[r].flatMap((v,i)=>i!==r&&v===z?[i]:[]));
 for(const s of groups){
  const d=new Map(s.map(i=>[i,s.filter(j=>M[i][j]).length]));
  s.sort((i,j)=>d.get(j)-d.get(i));
 }
 const v=[r,...groups.flat()];
 for(let i=0;i<23;i++)for(let d=1;d<23;d++)
  if(M[v[i]][v[(i+d)%23]]!==(d<=D[v[i]]))throw Error('not round');
 return v.map(i=>D[i]&1).join('');
}
const word=read(E,0), opp=read(rev,0);
const blocks=(w,k)=>Array.from({length:w.length},(_,i)=>(w+w).slice(i,i+k)).sort();
if(word!=='10110110100101101110010'||[1,2,3].some(k=>blocks(word,k).join()!==blocks(opp,k).join())
 ||blocks(word,4).filter(v=>v==='1100').length!==1||blocks(opp,4).includes('1100'))throw Error('horizon');
const bits=w=>[...w].reduce((v,c,i)=>c==='0'?v|(1<<i):v,0), w=bits(word);
const mask=(1<<23)-1, L=z=>((z<<1)|(z>>22))&mask, R=z=>(z>>1)|((z&1)<<22);
const step=z=>L(z)^R(z);
function adv(z,k){for(let i=0;i<k;i++)z=step(z);return z}
function rotation(a,b){for(let i=0;i<23;i++,b=L(b))if(a===b)return true;return false}
if(adv(w,2047)!==w||rotation(w,adv(w,23))||rotation(w,adv(w,89)))throw Error('clock');
if(rotation(w,bits(opp)))throw Error('chirality');

```
