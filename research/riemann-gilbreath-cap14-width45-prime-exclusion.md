# None of the six width-45 tapes occurs on primes through starting value 10^21

The [exact width-ceiling census](https://github.com/eliottcassidy2000/abstract-structures/blob/78efa105bb572c313478014cb711575a13c44ca8/abstract-concepts/gilbreath-cap-fourteen-exact-forty-five-admissible-width-ceiling.md) gives six admissible width-45 tapes with ordinary gaps ≤14 and at most two above 8. None has all 46 marked values prime for any start ≤10^21, even if one allows interlopers. In particular, the actual consecutive-prime bound in this range is at most 44 gaps for this model. I do not claim width 44 is attained or that this is an all-height exclusion.

Independent prime-residue scan: prime 53 gives a wheel modulus 32,589,158,477,190,044,730. For each row below, the wheel class count and the number of candidate starts in (997,10^21] are shown. Residue tests for primes 59 through 997 then leave no candidate. Starts through 997 are treated by trial division, so equality with a wheel prime is never mistaken for compositeness.

| half-gap word | ordinary span | wheel classes | candidates above 997 |
| --- | ---: | ---: | ---: |
| `121243233313242343324323331332124321215613231` | 230 | 90000 | 2761639 |
| `121231321233133323423124324231332123432151512` | 216 | 54432 | 1670246 |
| `121243233313242342424323331332124321215613231` | 230 | 90720 | 2783780 |
| `132316512123421233133323424243242313332342121` | 230 | 90720 | 2783744 |
| `215151234321233132423421324323331332123132121` | 216 | 54432 | 1670251 |
| `132316512123421233133323423343242313332342121` | 230 | 90000 | 2761687 |

This tests 14,431,347 wheel candidates in total. It checks only marked positions and never assumes that they are consecutive. The following replay uses exact integer CRT and, for each remaining prime, keeps the quotient shift separately from the fixed residue. This separates a local admissibility certificate (every prime omits some residue) from the much stronger demand that one *bounded integer start* pass all tests at once.

```js
function run45(data,L){
const ps=[];for(let p=2;p<=997;p++)if(ps.every(q=>p%q))ps.push(p);
const trial=x=>{if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;};
const out=[];
for(const {w,O} of data){
 const A=ps.map(p=>{const M=new Uint8Array(p).fill(1);for(let o of O)M[(p-o%p)%p]=0;return M;});
 let M=1n,R=[0n];
 let n=0;
 for(;ps[n]<=53;n++){let p=ps[n],P=BigInt(p),S=[],a=A[n],step=Number(M%P);const offs=Array.from({length:p},(_,k)=>BigInt(k)*M);
  for(let r of R){let z=Number(r%P);for(let k=0;k<p;k++){if(a[z])S.push(r+offs[k]);z+=step;if(z>=p)z-=p;}}
  M*=P;R=S;
 }
 const rest=ps.slice(n).map((p,k)=>{const P=BigInt(p),a=A[n+k],b=Number(M%P);return {p,P,a,b,t:0};});
 const z=R.map(r=>rest.map(({P})=>Number(r%P)));
 let chk=0,alive=[],small=[];
 for(let x=2;x<=997;x++)if(O.every(o=>trial(x+o)))small.push(x);
 for(let h=0n;h<=L;h+=M){
  scan:for(let j=0;j<R.length;j++){let x=h+R[j];if(x<=997n||x>L)continue;chk++;
   for(let k=0;k<rest.length;k++){const q=rest[k];let y=z[j][k]+q.t;if(y>=q.p)y-=q.p;if(!q.a[y])continue scan;}
   alive.push(String(x));
  }
  for(const q of rest){q.t+=q.b;if(q.t>=q.p)q.t-=q.p;}
 }
 out.push({w,M:String(M),classes:R.length,checked:chk,small,alive});
}
return out;}
const words=["121243233313242343324323331332124321215613231","121231321233133323423124324231332123432151512","121243233313242342424323331332124321215613231","132316512123421233133323424243242313332342121","215151234321233132423421324323331332123132121","132316512123421233133323423343242313332342121"];
const data=words.map(w=>{const O=[0];for(const x of w)O.push(O.at(-1)+2* +x);return {w,O};});
console.log(run45(data,10n**21n));
```
