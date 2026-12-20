# Genus-four curves over F₃ realize two exterior-square ambiguities

[Gauss’s D₄ triality argument](https://github.com/eliottcassidy2000/math/blob/630063d4275a9d5650e4fa3b5f5148cfe09d7cd0/research/gauss-projective-paley-d4-triality-fourth-coefficient.md) predicts generic ambiguities for abstract reciprocal spectra. Here are **two actual pairs of genus-four hyperelliptic curves over F₃**, with equal second zeta coefficients over **every** extension but different zeta numerators even after allowing quadratic twist. These are not fully rational split branch sets; they test the underlying exterior-square data for nonsplit branch orbits, not the separate all-split hypothesis in some Paley reconstructions.

Write y²=f(x), with coefficients of f given low degree first. The first four elementary coefficients e=(e₁,e₂,e₃,e₄) of the Frobenius spectrum are listed after optionally replacing Frobenius by its negative (quadratic twist). Thus the actual numerator in this convention starts 1−e₁T+e₂T²−e₃T³+e₄T⁴.

| Pair | f coefficient vector | e | e₄ at q² |
|---|---|---|---:|
| A | 0101000001 | (0,3,0,0) | 324 |
| A | 1101000001 | (3,3,0,0) | −162 |
| B | 0222100101 | (0,0,4,−2) | 70 |
| B | 1102120101 | (2,0,−6,−14) | −74 |

In pair B the fourth coefficient over the base field already repairs the ambiguity (−2 versus −14). In pair A it does **not**: both fourth coefficients at q are zero, and extending to q² repairs it. Thus the generic proviso in the one-field fourth-coefficient repair is needed even on the hyperelliptic locus. Neither pair is asserted to be a generic triality orbit.

## Exact check

Each f is squarefree of degree nine, so it has genus four and one rational point at infinity. Count its points over F_(3^i) for i=1,…,4, reconstruct the first four elementary coefficients by Newton identities, and use the functional equation for the last four. If s_i denotes the Frobenius power sum, the second coefficient over extension i is (s_i²−s_(2i))/2. Equality for i=1,…,28 determines the degree-28 exterior-square characteristic polynomial, hence equality for every i. The base fourth coefficient and the one in the quadratic extension follow by the ordinary fourth Newton identity.

```js
const models=["0101000001","1101000001","0222100101","1102120101"];
const irr=[null,[0,1],[1,0,1],[1,2,0,1],[2,1,0,0,1]];
const expect=[[0,3,0,0],[3,3,0,0],[0,0,4,-2],[2,0,-6,-14]];
const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
function squarefree(a){
 let f=a.slice(),g=trim(a.slice(1).map((x,i)=>x*(i+1)%3));
 while(g.length){
  while(f.length>=g.length){
   const d=f.length-g.length,k=f.at(-1)*g.at(-1)%3;
   for(let j=0;j<g.length;j++)f[j+d]=(6+f[j+d]-k*g[j])%3;
   trim(f);
  }[f,g]=[g,f];
 }return f.length===1;
}
function field(n){
 const q=3**n, m=irr[n], D=Array.from({length:q},(_,i)=>
  Array.from({length:n},(_,j)=>Math.floor(i/3**j)%3));
 const enc=a=>a.reduce((s,x,j)=>s+(x%3+3)%3*3**j,0);
 const add=(a,b)=>enc(D[a].map((x,j)=>x+D[b][j]));
 function mul(a,b){
  const t=Array(2*n-1).fill(0);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)t[i+j]+=D[a][i]*D[b][j];
  for(let i=2*n-2;i>=n;i--)for(let j=0;j<n;j++)t[i-n+j]-=(t[i]%3)*m[j];
  return enc(t.slice(0,n));
 }
 const sq=new Set(Array.from({length:q-1},(_,i)=>mul(i+1,i+1)));
 if(sq.has(0)||sq.size!==(q-1)/2)throw Error("field");
 return a=>{
  let t=0;
  for(let x=0;x<q;x++){
   let v=0;for(let j=a.length-1;j>=0;j--)v=add(mul(v,x),a[j]);
   t+=v===0?0:sq.has(v)?1:-1;
  }
  return -t;
 };
}
const counts=[1,2,3,4].map(field);
function ext(E){
 const s=[0n];
 for(let n=1;n<=56;n++){
  let a=0n;for(let j=1;j<=Math.min(n-1,8);j++)a+=(j%2?1n:-1n)*E[j]*s[n-j];
  if(n<=8)a+=(n%2?1n:-1n)*BigInt(n)*E[n];s.push(a);
 }
 const second=Array.from({length:28},(_,i)=>(s[i+1]**2n-s[2*(i+1)])/2n);
 const e4=n=>{const a=s[n],b=s[2*n],c=s[3*n],d=s[4*n];return(a**4n-6n*a*a*b+3n*b*b+8n*a*c-6n*d)/24n;};
 return {second:second.join(","),e4:[e4(1),e4(2)].map(Number)};
}
const res=models.map((m,i)=>{
 const f=[...m].map(Number);if(!squarefree(f))throw Error("singular");
 const s=[0,...counts.map(C=>C(f))],e=[1];
 for(let j=1;j<=4;j++){
  let v=0;for(let k=1;k<=j;k++)v+=(k%2?1:-1)*e[j-k]*s[k];
  if(v%j)throw Error("Newton");e.push(v/j);
 }
 if(e[1]<0||(e[1]===0&&e[3]<0)){e[1]*=-1;e[3]*=-1;}
 if(String(e.slice(1))!==String(expect[i]))throw Error("coefficient");
 const E=e.map(BigInt);E.push(3n*E[3],9n*E[2],27n*E[1],81n);return ext(E);
});
if(res[0].second!==res[1].second||res[2].second!==res[3].second||res[0].second===res[2].second)throw Error("exterior-square equality");
if(JSON.stringify(res.map(x=>x.e4))!==JSON.stringify([[0,324],[0,-162],[-2,70],[-14,-74]]))throw Error("fourth");
console.log(res.map(x=>x.e4));
```

## Archive lenses

- [March tournament coefficient hierarchy](https://github.com/eliottcassidy2000/math/commit/ab7e67a885bc5f3d401aac3452418c2935a16511): use Newton conversion to compare full polynomial data via power sums.
- [July reciprocal determinant layers](https://github.com/eliottcassidy2000/math/commit/03be48ed63f1f421bde15d741d8218ec0b7bf268): preserve reciprocity instead of trying to infer the second half of the spectrum from finitely many signs.
- [March failure of a coarse tournament injectivity invariant](https://github.com/eliottcassidy2000/math/commit/c5124fe003f519fde86ecde653d114861141604c): turn a possible generic obstruction into concrete collisions, and retain exact witnesses.
