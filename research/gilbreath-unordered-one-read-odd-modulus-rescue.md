# Unordered Gilbreath replacements: odd moduli rescue the one-read bank

Use the [one-late-read archive](https://github.com/eliottcassidy2000/math/blob/0075c1489995f64b3240e3fd5fbe3781524b2639/research/gilbreath-one-late-residue-read-terminal-coalescence.md) but allow arbitrary integer replacements. The initial given residue and the one paid row read use the same modulus.

For all 78,493 leading prime endpoints from 13 through one million, **one paid read is enough at each of moduli 5, 7 and 9**, even in the unordered model. In particular mod 5 handles 17,23,47 without a second read. The maximum first successful rows are respectively **79,85,79**, each at 841541. These are finite exact coalescence results, not an arithmetic proof that the leading wall always equals 1. At modulus 8, even the small endpoints 13 and 19 have no single successful row (the full diagonal was checked), unlike the ordered mod-8 class.

## Which modulus changes the structure?

This follows the [bounded-suffix phase law](https://github.com/eliottcassidy2000/math/blob/7d85ea56da3452c2815409cb45bfe013813c5997/research/gilbreath-bounded-suffix-one-late-read-phase-law.md). In its swept binary model, the reflected translation ray and the direct translation ray forbid up to two sites in the clock of the normalized true value F=t+S. Every two 1-drivers increment F by +2. For an odd modulus, +2 runs around the full residue cycle: any set of two forbidden sites leaves a good phase within two increments, costing at most four 1-drivers. For an even modulus the increment stays in a parity coset. The two rays have identical parity (the row-zero residues differ by 2(q−p)). Thus four 1-drivers still suffice at any even modulus at least 6, while even moduli 2 and 4 admit trapped swept models. For modulus 8 the observed failures therefore come from failing the conditions of the binary sweep or reaching the end of the available diagonal too early, not from a permanent two-ray trap inside the swept phase clock. This is the cyclic component distinction of the [odd-cycle Moore archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/paley_3_27_moore_edge_grid_platonic_trade_lattice_20261209.md) in a fully specified finite read problem.

## Replay

Use both canonical initial ray residues, then split and merge by the exact next driver. A successful test certifies coalescence at the named row regardless of whether later driver rows were stored.

```js
function run(N,M,cap,negative=false){
const P=[],s=new Uint8Array(N+1).fill(1);s[0]=s[1]=0;for(let j=2;j<=N;j++)if(s[j]){P.push(j);for(let i=j*j;i<=N;i+=j)s[i]=0;}
const md=x=>(x%M+M)%M;let D=[2],latest=[0],yes=0,no=[];
for(let i=1;i<P.length;i++){const p=P[i],q=P[i-1];let t=p,f=0;const DS=[p];let A=[[p-M*Math.floor((p-q)/M),Infinity]]; if(negative)A.push([q+md(q-p),Infinity]);
for(let j=0;j<D.length;j++){let b=D[j];t=Math.abs(t-b);DS.push(t);if(f||p<13)continue;
 let z=[];for(const[l,h]of A){const a=Math.max(l,b+md(l-b)),c=Math.min(h,b-md(b-l));if(a<=h)z.push([a-b,h-b]);if(c>=l)z.push([b-c,b-l]);}
 z.sort((a,b)=>md(a[0])-md(b[0])||a[0]-b[0]);A=[];for(const[l,h]of z){const e=A.at(-1);if(e&&md(e[0])===md(l)&&l<=e[1]+M)e[1]=Math.max(e[1],h);else A.push([l,h]);}
 const L=A.filter(a=>md(a[0])===md(t));if(L.length===1&&L[0][0]===L[0][1])f=j+1;
}if(p>=13){if(f){yes++;if(f>latest[0])latest=[f,p];}else no.push(p);}D=DS.slice(0,cap);}
return {N,M,yes,fail:no.length,first:no.slice(0,15),latest};
}

for(const M of [5,7,9]){
  const r=run(1000000,M,195,true);
  if(r.yes!==78493||r.fail!==0||r.latest.join()!==(M===7?"85,841541":"79,841541"))
    throw Error(JSON.stringify(r));
}
for(const N of [13,19]){
  const r=run(N,8,195,true);
  if(!r.first.includes(N))throw Error(JSON.stringify(r));
}
```
