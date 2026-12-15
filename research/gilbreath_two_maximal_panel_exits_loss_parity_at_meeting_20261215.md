# What survives when two marked prime-panel exits meet

**Proved locally, not a statement about the prime-2 wall.** Inherit the [actual-prime two-winning collars](gilbreath_growing_depth_two_winning_prime_collars_sqrt_log_20261215.md) and [single-exit loss law](gilbreath_real_prime_exit_last_winner_rebound_20261215.md). They keep the physical half-gaps alive on the two edges. At the meeting, one extra sidecar matters: the parity of the total number of times the two edges lose to a core-origin driver.

Take an even modulus Q=2M. The core consists of at least two consecutive odd primes all in class a mod Q; its immediately preceding and following primes are in classes b and c, respectively. Define the two exterior half-gaps L and R, and form the absolute-difference cone of the half-gap window from L through R. A loss is a step on a collar of the form |x−g| with current exterior height x and interior parent g>x. Before they meet, the two collars have faced exactly the corresponding end entries of the core-only triangle. This is the adjacency recurrence, not a statistical approximation.

Let ε_L,ε_R be −1 to the numbers of left and right losses. Then the meeting value is zero **modulo M** iff:

* if ε_L=ε_R, then b+c≡2a mod Q;
* if ε_L≠ε_R, then b≡c mod Q.

Indeed the core half-gaps and all their descendants are multiples of M. On an ordinary win |x−g| is x modulo M; on a loss it is −x modulo M. A tie has x≡0 and does not cause an ambiguity in the rule (either sign still gives zero). The two arriving residues are ε_L(a−b)/2 and ε_R(c−a)/2 mod M; absolute difference vanishes mod M exactly when they are equal.

## Consequence for actual maximal mod-six cores

For an interior **maximal** same-class run of primes above 3, the two exterior classes are equal to each other and opposite to the core class within {1,5}. They have opposite nonzero half-gap residues mod 3. On that class of cores there are no ties pre-meeting, and the final value is divisible by 3 **exactly when the total loss count is odd**. In particular two complete wins prohibit exact zero at the meeting. Odd total loss count is necessary but not sufficient for exact zero; the arriving integer heights must also match. This does not prove that Littlewood's arbitrarily deep guarded panels are maximal mod-six runs: the side classes in that construction are not controlled.

Under 20 million, there are 8,539 interior maximal mod-six runs with at least six primes, longest 15. The full cone and the separated two-collar calculation agreed in every case:

| Total loss parity | Exact zero meetings | Nonzero meetings |
|---|---:|---:|
| Even | 0 | 4,304 |
| Odd | 2,727 | 1,508 |

Only 47 of these had no losses on either side. Example: the six-prime run at 7,793 ends with both collar heights 4, giving zero after three left and two right losses. At 40,241 the two heights finish at 4 and 1 after five and four losses, giving a nonzero multiple of 3. Thus this is a binary orientation mark, not a substitute for the integer exit. The older [staircase odd-cycle calculation](https://github.com/eliottcassidy2000/math/blob/d9e9dd45db72df7816b07b4b7162d78878afbff6/01-canon/theorems/THM-322-staircase-cycle-count-formula.md) motivated multiplying the local signs rather than keeping just residue occupancy.

## Exact replay

```js
const cap=20000000,S=new Uint8Array(cap+1),p=[];
for(let x=2;x<=cap;x++)if(!S[x]){if(x>3)p.push(x);for(let j=x*x;j<=cap;j+=x)S[j]=1;}
const hist={},first={};let total=0,maxLen=0,collars=0,zeros=0,twoWin=0;
for(let i=0;i<p.length;){
 let j=i+1;while(j<p.length&&p[j]%6===p[i]%6)j++;
 if(i>0&&j<p.length&&j-i>=6){
  total++;maxLen=Math.max(maxLen,j-i);let l=(p[i]-p[i-1])/2,r=(p[j]-p[j-1])/2,v=p.slice(i+1,j).map((x,k)=>(x-p[i+k])/2),nl=0,nr=0;
  const left=[l],right=[r],origin=v.slice();
  while(v.length){const a=v[0],b=v.at(-1);
    if(l<a)nl++;if(r<b)nr++;
    l=Math.abs(l-a);r=Math.abs(r-b);
    left.push(l);right.push(r);v=v.slice(1).map((x,k)=>Math.abs(x-v[k]));}
  let direct=p.slice(i,j+1).map((x,k)=>(x-p[i+k-1])/2);while(direct.length>1)direct=direct.slice(1).map((x,k)=>Math.abs(x-direct[k]));const z=Math.abs(l-r),k=(nl+nr)%2,tag=[k,z===0?0:1].join();if(z!==direct[0])throw Error("two-rib vs full cone");
  if((z%3===0)!==(k===1)||l%3===0||r%3===0)throw Error("mod-3 disagreement");
  if(!nl&&!nr)twoWin++;
  if(z===0)zeros++;
  hist[tag]=(hist[tag]||0)+1;
  if(!first[tag])first[tag]={start:p[i],length:j-i,exterior:[p[i-1],p[j]],origin,left,right,nl,nr,z};
 }
 i=j;
}
if(total!==8539||maxLen!==15||twoWin!==47||zeros!==2727||hist['0,1']!==4304||hist['1,1']!==1508)throw Error('census');
console.log({total,maxLen,twoWin,zeros,hist,first});
```
