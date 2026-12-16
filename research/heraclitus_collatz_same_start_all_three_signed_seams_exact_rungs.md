# The three signed table seams can start together: all eight earliest rungs

Fix the exceptional Pell family with the two genuine length-32 Collatz joins. Compare the first table at time 3i+2 with the three delayed tables at times 3i+6, 3i+9, and 3i+12 on independently chosen signed rails. Require the full seams at moduli **47, 727, and 8975=25·359**, respectively, with **the same i** on the **same seed**. The exact first eligible window and first rung are:

| Signs in modulus order 47,727,8975 | First window i | First rung k | Admissible e mod 8 at that window |
|---|---:|---:|---:|
| +++ | 164 | 168 | 0 |
| ++− | 191 | 195 | 5 |
| +−+ | 53 | 57 | 5 |
| +−− | 3 | 7 | 5 |
| −++ | 157 | 161 | 5 |
| −+− | 334 | 338 | 0 |
| −−+ | 177 | 181 | 5 |
| −−− | 262 | 266 | 0 |

Each combination is realizable on every rung at or above its threshold, on an infinite exponent class. This measures first rungs of joint table seams, not least seeds, and adds no orbit join, square chord, or aliquot edge. The [two-sign square-chord exclusions](https://github.com/eliottcassidy2000/math/blob/fc888711636ba493a6a9066a02b1120edf9282e6/research/heraclitus_collatz_joint_47_727_seam_square_chord_cutoffs.md) remain a separate test.

## Why checking the same window is exact

Weil's [727](https://github.com/eliottcassidy2000/math/blob/189046ed1236ad3a5d9e34a9e58e574dfc0f5200/research/collatz-fixed-pair-next-signed-727-seam.md) and [25·359](https://github.com/eliottcassidy2000/math/blob/56aefd3d0edee9cdb66f97aac3a6a4dacbce8aff/research/collatz-fixed-pair-two-block-8975-seam.md) comparisons give one common shifted height Z_i=9B(9/8)^i/64. At each full modulus the necessary and sufficient congruence is Z_i=39s/64. For h=0,1,2 the later table uses size 36(9/8)^h Z_i−19s, so all three comparisons fit in the ascent iff i+4≤k. Resolve 8975 as the two coprime factors 25 and 359, retaining the same rail sign and the same window in both.

For a fixed i the admissible e-residues are read modulo 23,728,20,179 at 47,727,25,359 respectively. The only overlap between these exponent moduli is gcd(728,20)=4. Use the [exact rung fibers](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md): every exact rung k≥7 fixes one even and one odd dyadic class, and these always reduce to 0 and 5 modulo 8. For example every rung satisfies B≡0 mod 2^21, and the parity-branch lifting law forces the same low bits as the verified rung-seven residues. Therefore at 727 retain e modulo 8, and at 25 retain the same branch modulo 4. The other two moduli are odd and coprime to the rest. None of the odd factors involved divides P−1, so the integrality classes for the fixed pair add only the already-matched parity.

For each sign triple, scan increasing i, keeping both branches. A window is possible exactly when each of its four filtered lists is nonempty: their CRT compatibilities are exhausted by the branch restrictions. Necessity follows from any actual seed's local residues. For sufficiency, combine one entry of each list with an exact rung class and an integrality class, then take sufficiently large representatives in that single progression. The listed table is the first nonempty window in each sign triple; its branch persists at every higher rung. The replay also composes the CRT classes at the claimed first rungs and checks all six raw table congruences directly. The output's last column counts compatible phase choices at the winning window in its indicated branch (not physical seeds).

## Replay

```js
const P=14755320499n,J=3n**20n,K=92064214136n;
const E=[4920977179n,13043710528n,5666050279n,12298637428n];
const m=(a,p)=>(a%p+p)%p;
function inv(a,n){
 let b=n,u=1n,v=0n;a=m(a,n);
 while(b){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}
 if(a!==1n)throw Error('not invertible');return m(u,n);
}
function gcd(a,b){return b?gcd(b,a%b):a;}
function crt([a,n],[b,p]){
 const g=gcd(n,p);if((b-a)%g)throw Error('incompatible');
 const t=p/g===1n?0n:m((b-a)/g*inv(n/g,p/g),p/g);
 return [m(a+n*t,n*(p/g)),n*(p/g)];
}
const mul=([a,b],[c,d],p)=>[m(a*c+6n*b*d,p),m(a*d+b*c,p)];
function clock(e,p){
 let z=[1n,1n],v=[5n,2n];for(;e;e>>=1n,v=mul(v,v,p))if(e&1n)z=mul(z,v,p);return z;
}
function dyadic(k,branch){
 const n=1n<<BigInt(3*k+3),rhs=m(P*(1n<<BigInt(3*k)),n);
 let e=BigInt(branch%2),v=clock(e,n),U=[49n,20n]; // the square of 5+2 sqrt(6)
 const read=v=>8n*J*v[1]*v[1]+K-rhs;
 if(read(v)%64n)throw Error('branch base');
 for(let j=1;j<=3*k-3;j++,U=mul(U,U,n)){
  const modulus=1n<<BigInt(j+6);
  if(read(v)%modulus){e+=1n<<BigInt(j);v=mul(v,U,n);}
  if(read(v)%modulus)throw Error('missing dyadic lift');
 }
 if(Number(e%8n)!==branch||read(clock(e,n))%n)throw Error('wrong exact rung');
 return [e,1n<<BigInt(3*k-2)];
}
const spec=[[47n,23,23],[727n,728,121],[25n,20,20],[359n,179,179]];
function table([p,E,W]){
 const f=inv(64n,p),G=9n*inv(8n,p)%p,c=39n*f%p,ip=inv(P,p);
 const rows=Array.from({length:W},()=>[[],[]]);let u=1n,v=1n,z=1n;
 for(let i=0;i<W;i++){if(i&&z===1n)throw Error('short window period');z=z*G%p;}
 if(z!==1n)throw Error('bad window period');
 for(let e=0;e<E;e++){
  if(e&&u===1n&&v===1n)throw Error('short clock period');
  const B=m((8n*J*v*v+K)*ip,p);let z=m(9n*f*B,p);
  for(let i=0;i<W;i++,z=z*G%p){if(z===c)rows[i][0].push(e);if(z===m(-c,p))rows[i][1].push(e);}
  [u,v]=[(5n*u+12n*v)%p,(2n*u+5n*v)%p];
 }
 if(u!==1n||v!==1n)throw Error('bad clock period');return rows;
}
const rows=spec.map(table);
function choices(i,s,t,w,branch){
 const a=rows[0][i%23][s], b=rows[1][i%121][t].filter(e=>e%8===branch);
 const c=rows[2][i%20][w].filter(e=>e%4===branch%4), d=rows[3][i%179][w];
 return [a,b,c,d];
}
const result=[];
for(let s=0;s<2;s++)for(let t=0;t<2;t++)for(let w=0;w<2;w++){
 let found=false;
 for(let i=0;i<=334&&!found;i++)for(const branch of [0,5]){
  const r=choices(i,s,t,w,branch);
  if(r.some(x=>!x.length))continue;
  const k=Math.max(7,i+4), F=dyadic(k,branch);
  const local=r.map((x,j)=>[BigInt(x[0]),BigInt(spec[j][1])]);
  const a=E.find(x=>x%2n===BigInt(branch%2)),[e,M]=[F,[a,P-1n],...local].reduce(crt);
  if(e%F[1]!==F[0]||e%(P-1n)!==a||local.some(([a,n])=>e%n!==a))throw Error('CRT check');
  // Verify each pair of signed raw table sizes has the requisite zero residues.
  for(const [h,p,bit] of [[0,47n,s],[1,727n,t],[2,8975n,w]]){
   const z0=clock(e,p),B=m((8n*J*z0[1]*z0[1]+K)*inv(P,p),p);
   let z=m(9n*B*inv(64n,p),p);for(let j=0;j<i;j++)z=m(z*9n*inv(8n,p),p);
   const sign=bit?-1n:1n;let scale=36n;for(let j=0;j<h;j++)scale=m(scale*9n*inv(8n,p),p);
   if(m(64n*z-39n*sign,p)||m(scale*z-19n*sign,p))throw Error('raw seam');
  }
  result.push([s,t,w,i,k,branch,r.reduce((b,x)=>b*x.length,1)]);found=true;break;
 }
 if(!found)throw Error('missing sign pattern');
}
const wanted=[[0,0,0,164,168,0,8],[0,0,1,191,195,5,4],[0,1,0,53,57,5,4],[0,1,1,3,7,5,4],[1,0,0,157,161,5,4],[1,0,1,334,338,0,8],[1,1,0,177,181,5,2],[1,1,1,262,266,0,8]];
if(JSON.stringify(result)!==JSON.stringify(wanted))throw Error(JSON.stringify(result));
console.log(result);
```
