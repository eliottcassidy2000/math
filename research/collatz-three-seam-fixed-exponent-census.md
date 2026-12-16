# Collatz (32,32): exact seed-phase counts, including the unmarked complement

The [same-start test](https://github.com/eliottcassidy2000/math/blob/0478f49e3717bf8e0f32c48fd3c34daee9e1a259/research/heraclitus_collatz_same_start_all_three_signed_seams_exact_rungs.md) checks whether a window is available on some seed. The [least-period calculation](https://github.com/eliottcassidy2000/math/blob/5e3f99b8953523720819ba726a90204115b8afca/research/collatz-three-signed-seams-exact-period-and-dry-runs.md) separates the fixed-seed window period from the projected one. Here the counted object is different: marked **exponent classes on a fixed exact rung and branch**, including classes with no seam. In the atlas's [actual transport versus modular return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-transport-versus-modular-return.md) distinction, a table phase is not an actual orbit edge.

For each exact rung k≥7, fix the branch b=0 or 5 modulo 8 and one allowed integrality residue for that parity from the same-start test. Both constraints leave exactly D=23·91·5·179=1,873,235 equal-sized local exponent classes: divide the 728-period list by the already pinned factor 8 and the 20-period list by the pinned factor 4. The four residual periods are pairwise coprime and are coprime to the fixed integrality modulus in their odd parts. All residue classes stand for infinite arithmetic progressions of allowed exponents, not intervals in seed height. The same results apply to every integrality residue of the indicated parity.

For sign triple s and local window residue i at a site, count the compatible local exponents, not merely whether there is one. On the four window residue lists multiply the four counts and put the product at the CRT-combined window residue i in [0,9,963,140). A marked exponent is counted once across the full bank: on the odd-order clocks 47,727,359 it fixes the sign and a unique local window, and at 25 the 359 sign picks at most one window. Unique window residues on all four clocks give a unique joint i. The actual ascent then retains precisely i≤min(k−4,9,963,139). Thus the prefix sum is an exact phase census, and subtracting it from D gives the unmarked complement. For an additional exponent congruence filter, refine each local count on the common divisor with the new modulus before taking products, or weight by the corresponding CRT intersection sizes; applying an independent marginal density need not give the right count.

| Signs (47,727,8975) | Full count branch 0 | Full count branch 5 |
|---|---:|---:|
| +++ | 78300 | 60900 |
| ++− | 81000 | 63000 |
| +−+ | 65250 | 52200 |
| +−− | 67500 | 54000 |
| −++ | 101790 | 79170 |
| −+− | 105300 | 81900 |
| −−+ | 84825 | 67860 |
| −−− | 87750 | 70200 |
| Any sign | 671715 | 529230 |
| No sign | 1201520 | 1344005 |

At rung 338, only **40** branch-0 classes and **26** branch-5 classes are marked inside the ascent; the unmarked complements are 1,873,195 and 1,873,209. A third-join veto using only marked cells would miss those classes. This does not exclude any extra inverse length, and the original pair remains genuine.

### Integer replay

```js
const P=14755320499n,J=3n**20n,K=92064214136n;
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
const [tot,bank]=(()=>{
const hits=[],out=[];
for(let s=0;s<8;s++)for(const b of [0,5]){
 const bits=[s>>2,s>>1&1,s&1,s&1];
 const opt=rows.map((r,j)=>r.flatMap((x,i)=>{const n=x[bits[j]].filter(e=>j===1?e%8===b:j===2?e%4===b%4:true).length;return n?[[i,n]]:[];}));
 let bank=[[[0n,1n],1]];for(let j=0;j<4;j++)bank=bank.flatMap(([z,w])=>opt[j].map(([i,n])=>[crt(z,[BigInt(i),BigInt(spec[j][2])]),w*n]));
 const tot=bank.reduce((v,[z,w])=>v+w,0), hist={};for(let [z,w] of bank){hits.push([Number(z[0]),s,b,w]);hist[w]=(hist[w]||0)+1;}
 out.push([s,b,opt.map(x=>x.reduce((v,[i,n])=>v+n,0)),tot,hist]);
}
return [out,hits]
})();
const n=[7,57,168,195,338,1000,10000,9963143].map(k=>[0,5].map(b=>bank.reduce((z,[i,s,c,w])=>z+(b===c&&i<=k-4?w:0),0)));
if(JSON.stringify(n)!=='[[0,4],[8,8],[16,12],[16,18],[40,26],[72,70],[618,522],[671715,529230]]')throw Error('clipped counts');
const d=23*91*5*179;if(d!==1873235)throw Error('modulus');
console.log(tot,n);
```
