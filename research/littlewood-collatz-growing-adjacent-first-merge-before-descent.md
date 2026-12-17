# Arbitrarily late adjacent Collatz joins strictly before the odd seed descends

Use the positive shortcut T(x)=x/2 for even x and (3x+1)/2 for odd x. For every m≥8 there is an entire progression of adjacent starts n,n+1 with **first equal-time meeting at exactly m+11 shortcuts**, where the larger, odd seed n+1 stays strictly above itself at every positive time through the meeting. In all but finitely many members of each progression the first meeting is also the first common vertex with different clocks allowed. Thus this is a family of smaller-seed join certificates **before** the odd orbit's first height drop, not the old contracting adjacency keeper. It does not bound the time to a join with *some* smaller seed, or establish such a certificate for every seed.

## An expanding reversal

Set n=2^m u−2 with u odd, and X=3^(m−1)u. In the first m steps the lower start takes one halving followed by m−1 odd steps, while the upper seed takes m consecutive odd steps. Their next pair is X−1, 3X−1. For X≡25 mod 32 the next five words are respectively `00011` and `01000`, with 0 meaning a halving:
```
T^5(X−1)   = (9X+31)/32,
T^5(3X−1)  = (9X−1)/32.
```
The starts are adjacent again, but have swapped order. Their shared slope on this block of m+5 steps is 3^(m+1)/2^(m+5)>2 when m≥8. The upper seed's earlier prefix slopes are all strictly larger than one: its initial m odd steps increase, and the five-step tail reaches its smallest prefix multiplier at the final step or at time one. All affine offsets on the plus rail are nonnegative.

Require now **3^(m+1)u≡449 mod 2048**. This implies X≡25 mod 32 and makes the new lower height 14 mod 64. For two adjacent numbers L=64v+14 and L+1, the six parity words `011101` and `111100` land at the common height 81v+20; their intermediate equal-time heights are distinct. Both words have minimum prefix slope at least 1/2. Thus even after the initial expanding reversal, the odd original seed remains above itself during the terminal six steps. The common height is
```
M = (3^(m+5)u + 4591)/2048.
```
Since the pair is distinct at the reversal, determinism also forbids an earlier equal-time meeting.

Every parity word remains fixed on this progression in u. Different time indices have unequal slopes, by unique factorization of powers of 2 and 3, so any asymmetric equality between the two histories excludes at most one u. Remove at most O(m²) points to obtain a genuine first common vertex at the equal-time meeting. Examples: n=264,958 first joins n+1 after 19 shortcuts at 805,727; n=103,481,342 first joins n+1 after 27 shortcuts at 8,064,891,461. The odd seed has not yet descended in either case.

The bounded least positive u in each congruence gives first **equal-time** meeting height Θ(n^(log₂3)) and time log₂ n+O(1). After removing every potentially asymmetric join, one can still choose u=O(m²), giving first common vertex at time log₂ n−O(log log n) with height n^(log₂3−o(1)). These bounds describe this explicit family, not a universal coalescence law.

The earlier [adjacent-merger construction](https://github.com/eliottcassidy2000/abstract-structures/blob/34dbc15a3463966e399d62da3a961107560e46f9/abstract-concepts/collatz-adjacent-starts-arbitrarily-late-mergers.md) repeats a contracting 3/4 block and therefore cannot give this no-drop conclusion for its repeated odd seed. The [persistent mod-three mark obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-persistent-mark-adjacent-merger-needs-low-excursion.md) also does not rule this out: the family does not require all odd-source marks to persist. The no-drop mark follows the original seed across the reversal, rather than being reassigned to whichever rail is higher.

## Replay

```js
console.log((()=>{
const mod=(x,q)=>(x%q+q)%q;
const inv=(x,q)=>{for(let j=1n;j<q;j++)if(x*j%q===1n)return j;throw x};
const T=x=>x&1n?(3n*x+1n)/2n:x/2n;
function trail(x,k){const h=[x];for(let j=0;j<k;j++)h.push(T(h.at(-1)));return h;}
const rows=[];
for(let m=8;m<=64;m++){
 const g=3n**BigInt(m+1), u=449n*inv(g%2048n,2048n)%2048n;
 let n=(1n<<BigInt(m))*u-2n, k=m+11;
 let v=(3n**BigInt(m+5)*u+4591n)/2048n;
 let a=trail(n,k),b=trail(n+1n,k);
 if(a[k]!==v||b[k]!==v||a.slice(0,k).some((x,i)=>x===b[i])||b.slice(1).some(x=>x<=n+1n))throw [m,n,a,b];
 if(m===8||m===16||m===64)rows.push([m,n.toString(),(n+1n).toString(),k,v.toString(),new Set(a.slice(0,-1)).size+new Set(b.slice(0,-1)).size===new Set(a.slice(0,-1).concat(b.slice(0,-1))).size]);
}
return rows;
})());
```
