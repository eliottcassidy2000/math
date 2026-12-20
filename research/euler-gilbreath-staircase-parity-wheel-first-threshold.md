# The first wheel that can help the Gilbreath parity staircase

The [adaptive staircase](https://github.com/eliottcassidy2000/math/blob/ea6f5734dbc74e8c43c94228d2c18e7295828fa5/research/euler-gilbreath-adaptive-staircase-integer-debt.md) permits every parity history of its bounded appends. The [streaming exact phase bank](https://github.com/eliottcassidy2000/math/blob/fddd803ce776963cf87f59d5e6f715be717c2c41/research/gilbreath-odd-period-staircase-renewal-and-streaming-pascal.md) makes exact tracking cheap. Here is an exact criterion for when adding a wheel can possibly help, together with improved finite certificates without any wheel.

Use half-positions x=(p−1)/2, keeping x for which 2x+1 is coprime to the odd wheel modulus W. Let J be the largest cyclic gap of the eligible x residues mod W. **For half-gap cap H, every finite parity history lifts from every eligible start iff H≥2J.** Sufficiency is even online: in either desired parity the first J positive candidate gaps at most 2J are an arithmetic progression of step 2. Dividing this progression by 2 changes the excluded class at each odd prime to a single translated class; CRT makes the transformed wheel a translate of the same wheel, so one of J consecutive candidates works. For necessity request only even gaps; eligible x along one parity lattice have periodic gaps twice those of the wheel. A 2J jump cannot be crossed for H<2J, and positive even steps cannot continue forever without crossing one. There is thus a finite all-even history that fails. This is about available wheel successors, not about consecutive primes.

Ending wheels at 3,5,7,11,13,17,19 give exact thresholds 4,6,10,14,22,26,34. Hence at cap 16 the 11-wheel cannot help a parity-only bank, but the 13-wheel can. From 99,991 itself we verified three fixed rejected histories of lengths 68,39,37 for wheels ending at 13,17,19. Each reachability list first becomes empty at the final bit; the final eight sizes are 7,6,5,4,3,2,1,0.

```js
const Wd=[[13,"01000100001001000010011111000000000000000000000000000000000000000000"],
[17,"010001000011001110000000000000000000000"],
[19,"1000100001100001000000000000000000000"]];
const P=[3,5,7,11,13,17,19];
const gcd=(a,b)=>b?gcd(b,a%b):a;let W=1,th=[];
for(const p of P){
  W*=p;let a=-1,b=-1,J=0;
  for(let i=0;i<W;i++)if(gcd(2*i+1,W)===1){
    if(a<0)a=i;if(b>=0)J=Math.max(J,i-b);b=i;
  }
  th.push(2*Math.max(J,W+a-b));
}
if(th.join()!=="4,6,10,14,22,26,34")throw Error("threshold");
for(const [p,w] of Wd){
  let S=new Set([49995]),z=[];
  for(const bit of w){
    S=new Set([...S].flatMap(x=>Array.from({length:8},(_,i)=>x+2*i+(bit==="0"?2:1)))
      .filter(y=>P.filter(q=>q<=p).every(q=>(2*y+1)%q)));
    z.push(S.size)
  }
  if(z.indexOf(0)!==w.length-1||z.slice(-8).join()!=="7,6,5,4,3,2,1,0")throw Error(p);
}
```

## Stronger guaranteed continuations by exact shallow splitting

Starting with the same prime prefix, propagate the first few appends as exact right diagonals; only fall back to the adaptive staircase when its guaranteed horizon reaches the target. Verified minima at caps 4,8,16,64 are respectively **at least 126,124,109,54** arbitrary appends, using 17,17,145,65 tested nodes, depths at most 3,2,2,1. Prefixes passed the integer wall check directly. These are sufficient certificates, not that the horizons are optimal. No wheel restriction was used here. The following wraps the linked adaptive replay with its streamed parity bank (the tapered variant gives the same results).

```js
function append(A,x){
  const B=new Uint16Array(A.length+1);
  for(let i=0;i<A.length;i++){B[i]=x;x=Math.abs(x-A[i]);}
  if(x>1)throw Error("unsafe split prefix");B[A.length]=x;return B;
}
function split(A,H,K,max){
  let nodes=0;
  function f(B,d){
    nodes++;
    if(d+hybrid(B,H).h>=K)return true;
    if(d>=max)return false;
    for(let b=1;b<=H;b++)if(!f(append(B,b),d+1))return false;
    return true;
  }
  return [f(A,0),nodes];
}
const [p,A]=diagonal(100000);
for(const [H,K,max,n] of [[4,126,3,17],[8,124,2,17],[16,109,2,145],[64,54,1,65]]){
  if(p!==99991||split(A,H,K,max).join()!==[true,n].join())throw Error(H);
}
```

The first threshold is a way to avoid expensive but impotent wheel choices. The next joint test is whether *the minimizing history for a specific live band* survives the 13-wheel, not merely whether some parity history is blocked. No unbounded renewal or primality conclusion follows.
