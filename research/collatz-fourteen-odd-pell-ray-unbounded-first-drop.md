# Both squares survive arbitrarily long later ascents on the 14-odd Pell ray

The [displayed 14-odd and 22-step square-rival ray](https://github.com/eliottcassidy2000/math/blob/9418e7ff7e2c937d4c9fb3da2a4a9eeaf7dc7a44/research/collatz-fourteen-odd-second-cooling-sharp-22-double-square.md) has both a square chord and an actual smaller square rival at the second cooling landing. The exponent subdivision j in the marked exponent 2684+9216j [has two branches](https://github.com/eliottcassidy2000/math/blob/3e23aa80d17f3f9aa1c66c0a5b1a950ae1046263/research/littlewood-collatz-fourteen-odd-pell-cooling-split-terminal-nonsquare.md): odd j has exactly three cooling halvings. On that branch **the first-drop time is unbounded** across the marked lifts. For every h≥1, exactly a fraction 2^(−h) of odd j take an odd shortcut, an even shortcut, then at least h further odd shortcuts after cooling. Every one of those iterates stays above the original seed. This is a family of long finite ascents, not an infinite positive orbit.

## The chord-root register retains all its odd residues

Put P=4848505, D=14545515. Write c for the chord root, r for the square rival root, X=2048c and Y=9r for the Pell coordinates. Let a+b√D be the common stride ε^9216. The known residue 1+2048√D mod 4096 gives v₂(b)=11 and a≡1 mod 4096. By norm one, v₂(a−1)=2v₂(b)−1. Under repeated squaring, the coefficient of √D doubles times an odd integer; any odd power preserves its valuation by the binomial formula. Thus for the m-th stride, v₂(b_m)=11+v₂(m) and v₂(a_m−1)=21+2v₂(m). Along the ray Y is odd and X is divisible by 2048. The identity
```
c(j+m)−c(j) = (a_m−1)c(j) + D (b_m/2048) Y(j)
```
therefore has valuation exactly v₂(m). Consequently j mod 2^t runs bijectively through c mod 2^t. Since c(0) is even, odd j runs bijectively through the odd chord-root classes.

## A two-step bridge to the growing odd ray

On odd j let u=(4c²+5)/P, n=2^14u−1, and let w=(3^14u−1)/8 be the odd terminal landing. An odd shortcut followed by an even shortcut leaves (3w+1)/4 when w≡1 mod 4. Requiring that value to be −1 mod 2^h gives exactly
```
3w+5 ≡ 0 mod 2^(h+2)
3^15 c² + 62784805 ≡ 0 mod 2^(h+3).
```
The second equation includes the required w≡1 mod 4. Its right-hand square target −62784805/3^15 is a 2-adic unit congruent to 1 mod 8. It has four roots modulo 2^(h+3), so the exact fraction within odd j is 4/2^(h+2)=2^(−h). Starting from −1 mod 2^h fixes h consecutive odd shortcut bits. Before that run, (3w+1)/4=(3^15u+5)/32 stays above the original seed for every positive u. Every further odd step increases the actual positive height. No second choice of the seed or rival was made.

In fact **every** finite parity word after the two-step bridge can be prescribed. The bridged height is (3^15(4c²+5)+5P)/(32P). Given any target residue for that height modulo 2^t, solving for c² gives one residue modulo 2^(t+3), and that residue is always 1 mod 8. Hence the height ranges over all 2-adic residues as c ranges over the odd classes, with equal multiplicity; the finite shortcut parity coding is a bijection on residues. In particular, prescribe h odds followed by sufficiently many evens to force a strict drop for all sufficiently large lifts in that cylinder. This makes the unboundedness a statement even about the **finite** first-drop times, not merely longer certified prefixes.

## Modular replay of the first seven corridor lengths

```js
const D=14545515n,e=[62165475726673982425678603004517676584303453569340922954907810707231738264771792835691424318137626n,16299891375034046129279218739865228093746610952934497217399670221736698020004057828236992393485n];
function mul([x,y],[a,b],m){return[(x*a+D*y*b)%m,(x*b+y*a)%m];}
function pow(n,m){let x=[1n,0n],a=e;while(n){if(n&1)x=mul(x,a,m);a=mul(a,a,m);n>>=1;}return x;}
const p0=[791896980254742280n,207636708438013n];

const M0=4848505n;
function inv(a,p){for(let i=1n;i<p;i++)if(a*i%p===1n)return i;throw Error('inv');}
const mod=(a,m)=>(a%m+m)%m;

const unit=pow(9216,1n<<14n);if(unit[0]%4096n!==1n||unit[1]%4096n!==2048n)throw Error('stride');
for(let l=1;l<=7;l++){
 const M=1n<<BigInt(l+3),N=M*2048n;
 let v=mul(p0,pow(2684,N),N),g=pow(9216,N),odd=new Set,hit=0;
 for(let j=0;j<Number(M);j++){
  if(v[0]%2048n||v[1]%2n!==1n)throw Error('coordinates');
  const q=v[0]/2048n;
  if(j%2){odd.add(String(q));if((3n**15n*q*q+62784805n)%M===0n)hit++;}
  v=mul(v,g,N);
 }
 if(odd.size!==Number(M)/2||hit!==4)throw Error('marked density');
}
```
