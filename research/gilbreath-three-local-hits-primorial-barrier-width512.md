# Three local Pascal first hits: the 17/4 primorial barrier

Keep ordered initial letters 1 and 5, with common positive even filler C and scale K and 3∤C, and let both later letters and both later masks vary. All four widths are b, a power of two at least 8, and all three seams must have their first strict exceedance at local depth b. Require joint prime-wheel admissibility. Put P=∏(p≤b+1).

**Proved:** the largest gap is strictly greater than **17P/4**, and at least **5P** if the last mask is full. Any cap strictly below **30P/7** forces the full second block's gap to be P and the later letters to be **13,31**, both alternating. This reduces two free letters to a single ordered scale search. At widths **256 and 512** the exact optimum is `(17P+13eD)/4`, with e=14783 and 630857 respectively and D defined below. The relative excess over 17P/4 is less than 1.4×10^-27 at width 512. Compare the [2P barrier for two local hits](https://github.com/eliottcassidy2000/math/blob/caedb3e946c4e72513b7310c514a9a7599d7b0bd/research/gilbreath-two-local-first-hits-sharp-through-width-2048.md) and [sharp width-eight three-hit caps](https://github.com/eliottcassidy2000/math/blob/f65a99aed1e69ee76ca357829dd52324309f81df/research/gilbreath-four-pascal-blocks-three-local-hits-width-eight.md). No asymptotic attainment or consecutive-prime realization is asserted.

## Barrier and forced letters

Write F=C+5K, G=C+aK, H=C+dK for the three later marked gaps. The local first-hit tests are K>F/8, G>2F, H>2G (each new mark must rise because all marks are positive), so H>4F. The full middle block requires P|F. If it is not P, H>8P. If the last mask is full, P|H and H>4P already give H≥5P. With F=P, a full third block similarly gives G≥3P and H>6P.

In the remaining case both later letters are 1 mod 3 by the ternary wheel, and a>10. If a≥16 then G≥P+11K>19P/8, hence H>19P/4. If a=13 the fourth letter must exceed 26 and so is either 28 or at least 31. For d=28 the hit requires C<2K, hence K>P/7 and H=P+23K>30P/7. For d≥31, H≥P+26K>17P/4; if d≥34, H>P+29P/8=37P/8, above the forcing cap. This covers every case without assuming a witness exists near the barrier.

## Scale test

For odd p≤b+1, p≠3, F=P implies C≡−5K. If K is a unit, normalizing the offsets by K gives exactly the fixed tape C=−5,K=1. If K=0 the whole tape collapses. Therefore D is 2 times the product of those odd primes for which this normalized four-block tape fills. In addition the ternary wheel requires that K be a unit. Write J=P/D and K=tD. Then t starts at floor(J/8)+1 and the cap increases with t. For primes b+1<p≤4b+1 test the actual tape C=P−5K, recording the forbidden scale classes; larger primes are harmless by cardinality. The first winner has e=8t−J, and H=P+26K=(17P+13eD)/4. At both cited widths it lies below 30P/7, so all other shapes and letters have already been excluded.

```js
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;}
const mod=(x,p)=>(x%p+p)%p;
const letter=(j,b)=>j<b?(j%2?0:1):j<2*b?5:j<3*b?(j%2?0:13):j%2?0:31;
function fills(b,p,C,K){
 let x=0,n=1;const s=new Uint8Array(p);s[0]=1;
 for(let j=0;j<4*b;j++){x=(x+C+letter(j,b)*K)%p;if(!s[x]){s[x]=1;if(++n===p)return true;}}
 return false;
}
const prod=ps=>ps.reduce((v,p)=>v*BigInt(p),1n);
for(const [b,expected] of [[256,14783n],[512,630857n]]){
 const Ps=Array.from({length:4*b+2},(_,p)=>p).filter(prime),S=Ps.filter(p=>p<=b+1),H=Ps.filter(p=>p>b+1);
 const P=prod(S),D=prod(S.filter(p=>p===2||p!==3&&fills(b,p,mod(-5,p),1))),J=P/D,T=J/8n+1n;
 const bank=H.map(p=>[p,Number(T%BigInt(p)),Number(J%BigInt(p)),new Int8Array(p)]);
 let found=null;
 for(let j=0;8n*(T+BigInt(j))-J<=expected;j++){
  const t=T+BigInt(j);if(t%3n===0n)continue;
  if(bank.every(([p,t0,F,w])=>{let k=(t0+j)%p,a=w[k];if(!a)a=w[k]=fills(b,p,mod(F-5*k,p),k)?-1:1;return a===1;})){found=t;break}
 }
 if(found===null||8n*found-J!==expected||182n*found>=23n*J)throw Error('optimum '+b);
 const K=D*found,C=P-5n*K;
 if(!(C>0n&&C<3n*K&&3n*K>C))throw Error('hits');
 for(const p of Ps){
   let x=0n,q=BigInt(p);const set=new Set([x]);
   for(let j=0;j<4*b;j++){x=(x+C+BigInt(letter(j,b))*K)%q;set.add(x);}
   if(set.size===p)throw Error('independent physical replay '+[b,p]);
 }
}
```
