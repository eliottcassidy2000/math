# Mod 8 rules out all larger-terminal aliases on the checked leading prefix

Extends [the prime-labelled mod-4 alias](https://github.com/eliottcassidy2000/math/blob/48003eac53d23558faa036ae466bfccad1f8fa37/research/gilbreath-prime-terminal-aliases-all-dyadic-precision-mixed-ledger.md) while keeping the same binary mixed-parity comparison ledger. Here "larger-terminal alias" means replacing only the true final prime p by a larger x and retaining the entire triangle modulo 8 and every mixed-parity mark. The replacement **need not be prime**.

**Exact finite result.** For every true endpoint from p=13 to 139,999, no larger-terminal alias changes the leading apex. There are 913 prime replacements and 5,204 composite replacements that pass the mod-8/ledger tests, but all have apex 1. The early examples p=5 and 11 are outside this range and do admit aliases even at arbitrary fixed dyadic precision. This does not settle endpoints above 139,999, replacements below p, or changes at more than one position.

## The first rigid gate turns the infinite search into a finite one

Write b_j for the fixed drivers on the last diagonal, and r_j for the true moving value entering gate j. If r_j−b_j is negative and not divisible by 4, the mod-8 read forces the negative sign at that gate. Indeed the two hypothetical output residues, d and −d, differ when 2d is nonzero mod 8. Let j be the first such gate and B=sum_(i≤j) b_i. Any x≥B follows the nonnegative subtraction path through j, since every earlier partial sum is at most B. It then cannot match the true mod-8 output at j if all previous residues have matched. The potential equality x=B also fails, since the true residue at this rigid gate is nonzero. Thus every alias lies in the finite strict collar p<x<B, without imposing a prime-gap bound. For the p=139,999 example, B=140,001: even the first larger integer congruent to p mod 8 is already outside the collar.

All the unchanged triangle cells agree automatically. In the moving diagonal the first gate compares two odd labels, the intermediate gates two even values, and only the last gate is mixed, with the old leading driver 1. When the true last moving input is 0, preserving the mark forces the replacement's even last input to be 0, so the apex is 1 without any cutoff. When it is 2, the mod-8 rigid gate occurs at every one of the 6,491 eligible endpoints in the stated range. The greatest B−p is 202, at p=133,157. Enumerating the full collar on the residue progression p+8,p+16,… gives the exact result, without testing primality until merely classifying a passing replacement.

## Replay (JavaScript, exact integers in this range)

```js
const top=139999, Bmax=140300;
const prime=new Uint8Array(Bmax+1).fill(1);
prime[0]=prime[1]=0;
for(let p=2;p*p<=Bmax;p++) if(prime[p])
  for(let j=p*p;j<=Bmax;j+=p) prime[j]=0;
const P=[];
for(let p=2;p<=top;p++) if(prime[p]) P.push(p);
let D=[2], eligible=0, hi=0, pass=[0,0], tests=[0,0];
for(const p of P.slice(1)){
  let N=[p],v=p,sum=0,cap=0,last;
  for(let j=0;j<D.length;j++){
    sum+=D[j];
    if(j===D.length-1) last=v;
    const d=v-D[j];
    if(d<0 && d%4 && !cap) cap=sum;
    v=Math.abs(d); N.push(v);
  }
  if(v!==1) throw Error("true wall");
  if(p>11 && D.at(-1)!==1) throw Error("previous wall");
  if(p>11 && last!==0 && last!==2) throw Error("last input");
  if(p>11 && last===2){
    eligible++;
    if(!cap || cap>Bmax) throw Error("cap");
    hi=Math.max(hi,cap-p);
    for(let x=p+8;x<cap;x+=8){
      const kind=prime[x]; tests[kind]++;
      let y=x, ok=true;
      for(let j=0;j<D.length;j++){
        if(j===D.length-1 && y<=1){ok=false;break;}
        y=Math.abs(y-D[j]);
        if((y-N[j+1])%8){ok=false;break;}
      }
      if(ok){
        pass[kind]++;
        if(y!==1) throw Error([p,x,y]);
      }
    }
  }
  D=N;
}
if(eligible!==6491 || hi!==202 ||
   String(tests)!=="9876,1763" || String(pass)!=="5204,913")
  throw Error("census");
```

## Archive transfers

- [December bounded last-gap residue intervals](https://github.com/eliottcassidy2000/math/commit/57cdd40581a820e4640c7ac2c1f39e640397af77) keeps the varying final address on an interval. Here the first rigid comparison supplies its endpoint without a global height assumption.
- [Cap-two first-hit transfer](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02) motivates separating a verified true wall input from the possible perturbed right address. The mixed mark handles true input zero; the residue handles the input-two case differently.
- [Dyadic first-hit time dilation](https://github.com/eliottcassidy2000/math/commit/cafb2fc20454d51293edcc8c36d34b6a404813b1) keeps the comparison depth marked. The earliest rigid gate here cannot be replaced with an unordered list of residues.

This is a finite leading-wall test about single-terminal perturbations. It does not conflict with alias pairs on distinct interior prime windows, nor give an infinite bound for Gilbreath’s conjecture.
