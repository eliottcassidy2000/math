# Three wheel locations suffice with thirteen off-wall Gilbreath rows

The three cut locations **10, 19, 22** still certify all 8,191 later wall depths of the 8,192-gap panel with **off-wall colors only through row 13**. Use the wheel consisting of the odd primes through 23 at those locations. Keep positivity, cap 36, source residues mod 8, and starting prime 3. No wall color, individual exact half-gap, or additional prime anchor is supplied.

These are the [three locations found with the deeper color bank](https://github.com/eliottcassidy2000/math/blob/00a57990d483ad41915e798535bc6f85b86aa1fc/research/fermat-gilbreath-wall-free-three-primality-cuts.md). The reduction to 13 rows keeps the [three-site lower bound through cut 65](https://github.com/eliottcassidy2000/math/blob/7bfc41b13f409dca0dd3beaa6e8e587dee828aab/research/hardy-gilbreath-three-primality-sites-sharp-through-65.md): its two-site obstructions splice into the exact integer diagonal and match the larger color bank, even with full primality at their two sites. This is a claim about locations, not the number of individual divisions. No optimization of the wheel's predicates is needed for the composition.

## Handoff at row 83

Retain the right diagonal through depth 83 after each append. Match a measured residue only at a source or off-wall position in the supplied rows. Through cut 22 retain the reconstructed mark exactly (it is small under cap 36), and reject a mark divisible by a wheel prime unless it equals that prime. Carry a flag for any wall value greater than one. States with the same future data can merge; those with different flags cannot. At append 84 none of the surviving states has a bad flag. A separately computed [wheel-free off-wall row-83 reset](https://github.com/eliottcassidy2000/abstract-structures/blob/1f8d7b3e056c3a6dd03d67caa120e8b1695599ec/abstract-concepts/gilbreath-nine-wheel-predicates-thirteen-rows-full-binary-reset.md) takes exactly the same source and color inputs. Combining its off-wall entries with the screened wall gives a full binary row. Subsequent absolute differences of two bits are XOR.

Dropping to 12 rows leaves **18** bad states at the append-84 cutoff for this bank, even replacing its wheel by exact primality. This obstructs that particular startup scan, not every possible full-panel certificate with 12 rows: no claim is made that all 18 histories splice back into the full supplied tape.

## Startup replay

The replay stages the measured colors using the prime sieve, scans only the first 84 appends, and independently checks the 12-row control. The full finite tail follows from the identical-input wheel-free reset cited above.
```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=83, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function isPrime(p){for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2;}function scan(K,bank,track,H) {
 let data=[], live=[{d:[],prime:3,bad:false,first:[]}], max=1, row64=0;
 const last=22; const primes=[3,5,7,11,13,17,19,23];
 for(let n=1;n<=K;n++){
   data=step(data,actual[n-1]); const next=new Map();
   for(const {d,prime,bad,first} of live) for(let u=data[0]%8||8;u<=36;u+=8) {
     const p=prime+2*u;
     if([10,19,22].includes(n)&&(bank?primes.some(q=>p!==q&&p%q===0):!isPrime(p)))continue;
     const f=step(d,u);
     if(f.some((x,j)=>j!==0&&j<=H&&n!==j+1&&((x-data[j])%8!==0))) continue;
     const danger=track&&(bad||(n<=D+1&&f.at(-1)>1));
     if(n>D+1) row64=Math.max(row64,f[D]);
     const phase=n>=last?0:p;
     const z=n<=3?[...first,u]:first;const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger)+"|"+z;
     if(!next.has(key)) next.set(key,{d:f,prime:n>=last?0:p,bad:danger,first:z});
   }
   live=[...next.values()]; if(!live.length) throw Error("lost measured tape");
   max=Math.max(max,live.length);
 }
 return {bad:live.filter(s=>s.bad).length,max,row64,first:[...new Set(live.map(x=>x.first.join()))]};
}

const pass=scan(84,1,true,13), less=scan(84,1,true,12), exactLess=scan(84,0,true,12);
if(pass.bad!==0||less.bad!==18||exactLess.bad!==18||pass.first.join()!=="1,1,2")throw Error("census");
console.log({pass,less,exactLess});

```
