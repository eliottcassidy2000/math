# Actual residue-zero frontier: ten primes through 20 billion with three or four 12-gaps

Using [Fermat's gap budget](https://github.com/eliottcassidy2000/math/blob/cb19473b24f5df56a16f32e79fe8642762ecf268/research/fermat-gilbreath-zero-residue-all-twelve-gap-budgets.md), for true consecutive primes starting at most **20,000,000,000**, with all full gaps at most 10 except for at most B gaps of 12, the maximal residue-zero run has exactly **ten primes for B=3 and B=4**. Here residue zero means all adjacent absolute half-gap differences are 0 modulo 3. The all-height ceilings 11 and 14 remain open as attainability targets.

First starts:
- B=3: 9,968,552,147, with full gaps (12,12,6,6,6,12,6,6,6).
- B=4: 47,941,429, with full gaps (12,6,12,12,6,6,6,12,6).

Trial division checks every integer up to the last prime in each span. In the search there were 38 prime-marked ten-site placements, only five consecutive. For 11, 12, 13 and 14 sites, the numbers of prime-marked placements were 4,1,0,0, and none was consecutive. The two-defect run at 2,578,121,279 was independently found in this scan and by [Weil's all-height sharp result](https://github.com/eliottcassidy2000/math/blob/65e089c017ec70ce817af520167bdfbc62639f89/research/gilbreath-two-twelve-gaps-residue-zero-nine-consecutive-prime-witness.md); the new claims here are the three- and four-defect frontiers through the stated height.

Above 3 any run of three primes forces the common half-gap residue to vanish, so only 6 and 12 can occur. Starts through 149 were checked directly and give no additional long run (the exception starting at 3 has only three primes). Generate the exact admissible offset templates as in Fermat: divide by 6, follow all 1/2-step paths in the mod-35 wheel components of lengths 4 and 20, and discard paths covering a residue field for 11,13,17,19. For the four-defect budget this gives, at lengths 10–14, template counts 18,10,8,4,2. The union includes every three-defect template. Sieve each translate of each template against the wheel through 149. The surviving candidate counts are 320217,47116,11649,1746,221. Using a strong probable-prime test only as a *rejection* filter cannot discard a prime; trial division checks every surviving marked tuple and its interior guard list exactly. This is a finite computation, not a proof of Gilbreath or of the unbounded attainability of 11 or 14.

Replay (BANK is the explicit normalized template bank):
```js
const BANK=[[0,6,12,24,30,42,54,60,66,72,84,90,96,102],[0,6,12,18,30,36,42,48,60,72,78,90,96,102],[0,6,12,24,30,42,54,60,66,72,84,90,96],[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,18,30,36,42,48,60,72,78,90,96],[0,6,12,24,30,36,42,54,66,72,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90],[0,6,18,24,36,48,54,60,66,78,84,90],[0,12,18,30,42,48,54,60,72,78,84,90],[0,6,18,30,36,42,48,60,66,72,78,90],[0,12,18,24,30,42,48,54,60,72,84,90],[0,6,12,18,30,36,42,48,60,72,78,90],[0,6,12,24,30,36,42,54,66,72,84,90],[0,6,18,24,30,36,48,60,66,78,84,90],[0,6,12,24,30,42,54,60,66,72,84],[0,6,18,24,36,48,54,60,66,78,84],[0,12,18,30,42,48,54,60,72,78,84],[0,6,18,30,36,42,48,60,66,72,78],[0,12,24,30,36,42,54,60,66,72,84],[0,12,18,24,30,42,48,54,60,72,84],[0,6,12,18,30,36,42,48,60,72,78],[0,6,12,24,30,36,42,54,66,72,84],[0,6,18,24,30,36,48,60,66,78,84],[0,12,18,24,30,42,54,60,72,78,84],[0,6,12,24,30,42,54,60,66,72],[0,6,18,24,36,48,54,60,66,78],[0,12,18,30,42,48,54,60,72,78],[0,6,18,30,36,42,48,60,66,72],[0,6,18,30,36,42,48,60,66,78],[0,6,18,30,36,42,48,60,72,78],[0,6,18,30,36,48,60,66,72,78],[0,6,18,30,42,48,60,66,72,78],[0,12,24,30,36,42,54,60,66,72],[0,12,18,24,30,42,48,54,60,72],[0,6,12,18,30,36,42,48,60,72],[0,6,12,18,30,36,48,60,72,78],[0,6,12,18,30,42,48,60,72,78],[0,12,18,30,36,42,48,60,72,78],[0,6,12,24,30,36,42,54,66,72],[0,6,18,24,30,36,48,60,66,78],[0,12,18,24,30,42,54,60,72,78],[0,6,12,18,30,42,48,60,66,72]];
const lim=20000000000;
const ps=[];for(let p=2;p<=149;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const B=[2n,325n,9375n,28178n,450775n,9780504n,1795265022n];
function prime(num){
  if(num<2)return false;
  for(let i=0;i<8;i++){const q=ps[i];if(num%q===0)return num===q;}
  const n=BigInt(num),end=n-1n;let d=end,s=0;while(!(d&1n)){d>>=1n;s++;}
  for(const a of B){
    if(a%n===0n)continue;let r=1n,b=a%n,x=d;
    while(x){if(x&1n)r=r*b%n;b=b*b%n;x>>=1n;}
    if(r===1n||r===end)continue;
    let ok=false;for(let e=1;e<s;e++){r=r*r%n;if(r===end){ok=true;break;}}
    if(!ok)return false;
  }return true;
}
const rows=[];
for(const O of BANK){
  const screens=ps.map(p=>[p,Array.from({length:p},(_,i)=>O.every(o=>(i+o)%p!==0))]);
  let m=1,S=[0];
  for(const [p,a] of screens.slice(0,8)){const R=[];for(const x of S)for(let j=0;j<p;j++)if(a[(x+j*m)%p])R.push(x+j*m);S=R;m*=p;}
  S.sort((a,b)=>a-b);const checks=screens.slice(8);let hit=[],npre=0,tested=0;
  const gaps=Array.from({length:O.at(-1)/2-1},(_,i)=>2*(i+1)).filter(o=>!O.includes(o));
  for(let lo=0;lo<=lim;lo+=m)for(const x of S){const t=lo+x;if(t<=149||t>lim)continue;npre++;
    let j=0;for(;j<checks.length;j++){const [p,z]=checks[j];if(!z[t%p])break;}
    if(j<checks.length)continue;tested++;
    if(O.every(o=>prime(t+o)))hit.push([t,gaps.filter(g=>prime(t+g))]);}
  rows.push({O,m,classes:S.length,npre,tested,hit});
}
const exact=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return true;};
for(const {O,hit} of rows)for(const [t,G] of hit){if(!O.every(o=>exact(t+o)))throw Error('endpoint');const want=Array.from({length:O.at(-1)+1},(_,i)=>i).filter(i=>!O.includes(i)&&exact(t+i));if(want.join()!==G.join())throw Error('guard');}
for(let n=10;n<=14;n++){const a=rows.filter(r=>r.O.length===n);console.log(n,a.length,a.reduce((s,v)=>s+v.tested,0),a.reduce((s,v)=>s+v.hit.length,0),a.flatMap(v=>v.hit.filter(h=>!h[1].length)));}
```
