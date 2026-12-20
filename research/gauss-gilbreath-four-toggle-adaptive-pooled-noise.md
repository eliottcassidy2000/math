# Feedback on the four-toggle Gilbreath parity witness

[Heraclitus's fixed pooled bank](./heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md) and [Euler's actual plateau](./gilbreath-pascal-rise-clock-sharp-parity-witnesses.md) give an exact setting for a feedback experiment. Shift the four named toggle bits by their actual values. Success means the projected difference x is zero. All fifteen nonzero values are realized by deleting a subset of the named toggles. All 299 bad inputs have nonzero projection. Thus arbitrary pooled XORs with rereads on the original board and the four-coordinate equality oracle have exactly the same budget: restrict any full-board strategy to the deletion cube for the lower bound, and lift a projected strategy by the Pascal transform for the upper bound.

## A rank adversary and a sharp one-lie strategy

For rank k, t lies and e erasures, any adaptive linear bank with rereads requires at least k+2t+e attempts. Spend e erasures first and answer zero for the next k−1 reads. There is a nonzero x in the common kernel of those k−1, even if the masks were chosen adaptively. For the next at most 2t reads, whenever the true x and zero answers differ, alternate which history pays the lie; equal answers cost nothing. Thus a budget of k+2t+e−1 cannot distinguish x from zero. For no lies the bound is attained by querying a basis and retrying erasures.

With one lie, query the k basis bits and then their total parity. When the first 1 appears on a basis bit, repeat that bit twice or stop when it gets a second 1. Two 1s prove nonzero. Two subsequent 0s prove that basis bit zero and the first 1 was the lie under every surviving input, so just finish unread basis bits without redundancy. If the first 1 appears instead on the parity check, repeat that check once. All basis reports were 0, so under a nonzero input exactly one basis bit was 1 and the lie is already spent. Therefore the parity reread distinguishes. If all k+1 reports were 0, every nonzero input would require at least two lies. At most k+2 successful probes suffice; retry any erasure. In the plateau k=4, this gives **six** with one lie, versus seven fixed pools and eight fixed intervals. The only tool added is permission to reread an XOR.

## Two lies and the distinct-mask control

Enumerating adaptive states strengthens the rank lower bound for two lies at k=4 by one, for erasure totals 0, 1 and 2. Here a distinct mask means a distinct nonzero four-coordinate mask **after** projection; this is more restrictive than distinct physical queries on all twelve inputs. Distinct projected masks cost 7,8,9 with one lie and 10,11,12 with two lies (e=0,1,2). With rereads the exact triples are **6,7,8** and **9,10,11**.

### Exact recurrence
B[j] is the set of candidates that can explain the transcript with at most t−j lies. For agreement mask A, replace B[j] by (B[j] ∩ A) ∪ (B[j+1] minus A). The erasure branch leaves every B[j] unchanged. A decision is possible when B[0] excludes zero or all nonzero candidates. The recursion tests each permitted nonzero query against both binary branches and, when available, the erasure branch. Thus it proves upper and lower bounds without a probabilistic input model.

```js

function solve(t,e,distinct){
 const inc=Array(16).fill(0);for(let q=1;q<16;q++)for(let x=0;x<16;x++)if((x&q).toString(2).replace(/0/g,'').length%2)inc[q]|=1<<x;
 const memo=new Map();
 function f(B,E,Q,n){
 if(!(B[0]&1)||!(B.reduce((a,b)=>a|b,0)&65534))return true;
 if(!n)return false;
 let k=[B.join('.'),E,distinct?Q:0,n].join('/');
 if(memo.has(k))return memo.get(k)>0;
 for(let q=1;q<16;q++)if(!(Q>>q&1)){
 let N=distinct?Q|(1<<q):0;
 const g=m=>B.map((s,j)=>(s&m)|((B[j+1]??0)&(65535^m)));
 if(f(g(65535^inc[q]),E,N,n-1)&&f(g(inc[q]),E,N,n-1)&&(!E||f(B,E-1,N,n-1))){memo.set(k,q);return true;}
 }
 memo.set(k,0);return false;
 }
 let B=Array(t+1).fill(65535),n=0;
 for(;n<16&&!f(B,e,0,n);n++);
 return [n,memo.size,memo.get([B.join('.'),e,0,n].join('/'))];
}

for (let t=0;t<=2;t++) for(let e=0;e<=2;e++)
 console.log({t,e,distinct:solve(t,e,true)[0],rereads:solve(t,e,false)[0]});
```

The two-lie rank lower bound is 8+e; the exact recurrence strengthens it by one. An all-fault formula is not asserted. The certificate concerns the finite measured parity witness and does not imply Gilbreath's conjecture.

## Six *distinct physical* pools with one lie

The projected distinct-mask penalty disappears on the original board. Keep two independent outside toggle coordinates a,b. A bad word with s deleted named toggles has at most s−1 outside ones, because its total weight is at most three. The marked word has all outside toggles zero. All answers below are shifted to give zero at the marked word.

1. Ask the four named bits in sequence. If the first nonzero reply is to bit i, finish the remaining named bits, and also ask x_i+a and x_i+b. Reject upon any second nonzero reply; otherwise accept.
2. If all four replies were zero, ask the total named parity. If it returns one, ask that parity plus a. Reject if it also returns one; otherwise accept. If the parity returns zero, accept.

Every branch uses at most six distinct physical masks, because the Pascal chart is invertible. To see the first branch is sound, any bad survivor has exactly one nonzero report among the four named bits and zero on both modified checks. If s=1, then both outside bits are zero. If x_i=1 the two modified checks therefore require two lies; if x_i=0 the named reports already require two. If s=2, the named reads use the one lie and x_i must be one. Thus both a and b must be one, violating the outside budget of one. If s≥3, the named reads already require at least two lies. In the second branch, after four zeros a bad input has s=1, so its outside bits are zero and it has already spent its lie. Both named parity checks are then truthful and one. A good input never returns two ones.

The deletion-cube adversary proves six necessary even when rereads are permitted. This resolves one lie with distinct physical XORs at zero erasures, not the corresponding distinct interval problem or all erasure budgets. The mechanism is the slack inequality on named versus outside weight, not extra information in the projected code.

[Hadamard independently obtained the general reread formula](./hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md); the result above differs by forbidding every repeated physical mask.
