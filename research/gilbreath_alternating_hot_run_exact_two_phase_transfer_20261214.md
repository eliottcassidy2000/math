# Alternating hot runs have an exact constant-size transfer

[Euler's constant hot-run descriptor](https://github.com/eliottcassidy2000/abstract-structures/blob/d9b560e550aa333724598aed711216bf2fc3c888/cards/marked-ray-escape/gilbreath-hot-run-two-step-cocycle.md) replaces repeated copies of one driver by an arithmetic prefix and two phases. It extends to **two unequal alternating drivers**, with constant work to recover any internal height, independent of the length. A genuinely hot segment may need many pairs to settle even when the driver magnitudes differ by just one.

Write F_d(x)=|x−d|, and begin with a≤b. Put S=a+b, d=b−a. The pair map F_b F_a is exactly
```
x in [0,a]      -> x+d
x in [a,S]      -> S−x
x in [S,∞)      -> x−S.
```
The shared boundaries agree. When S=0 the map is identity. Otherwise this implies a constant-step program for any number k of pairs:

- Spend as many available pairs as possible on the high ray, at most floor(x/S), subtracting S each time.
- If pairs remain and x>b, reflect once to S−x<a.
- When x<a and d>0, spend as many available pairs as needed to reach [a,b], at most ceil((a−x)/d), adding d each time. The last such move never overshoots b.
- On [a,b] the reflection is an involution: apply it only if the remaining number of pairs is odd. If d=0, points below a are fixed by a pair.

For a>b, rotate the phase without discarding it: (F_b F_a)^k = F_b (F_a F_b)^(k−1) F_a for k≥1. For an odd observation depth 2j+1, compute the pair endpoint at j and apply F_a once. Thus internal odd heights remain recoverable. The descriptor stores the exact phase; neither the terminal value nor the unordered pair of driver values specifies every internal height. Each arithmetic segment yields an affine even subsequence and an absolute affine odd subsequence, so counts or the last position above any fixed threshold can be obtained by solving the corresponding one-dimensional inequalities, then checking the two periodic phases. No expansion of the interior is required for those queries.

The sorted pair can be slow to reach its two-cycle: take consecutive drivers (a,a+1) and entrance 2a. The first pair reflects to 1 and then the low ray adds one per pair, reaching the core only after a pairs (a≥1). Thus small separation is not an instant-reset witness. The shortcut wins by representing the drift, not by declaring immediate cooling.

## Actual prime strip

Among exact depth-96 half-gap edge strips through prime 609,997, there were **1,005** maximal nonconstant alternating runs of length at least four with both drivers hot, and **8,617** with one hot driver. The longest both-hot run was **10** entries alternating **3,15** at depth 6 of the edge ending at prime **114,553**. The longest one-hot run was **16** entries alternating **2,0** at depth 7 of the edge ending at **536,111**. Runs are maximal inside the observed strip; a run touching its endpoint may extend farther. This supplements constant blocks; it does not count a saving in the final cooling inequality or establish that all real hot seams are periodic.

The discrete archive routes were [Fano–Golay block extensions](https://github.com/eliottcassidy2000/math/blob/5bf996ed956d37058abeb59d2ac946b5b76bc702/04-computation/projective_geometry_deep.py) for remembering the extra phase when enlarging a module; [the transfer-polynomial parameter experiment](https://github.com/eliottcassidy2000/math/blob/b462ec8532a0686f1076f6dd33457f8a42184498/04-computation/transfer_indpoly_connection.py) for retaining an internal observable rather than only its terminal value; and [the Fermat–Zeckendorf summand graph](https://github.com/eliottcassidy2000/math/blob/892678d380afefece009d99b39445e2add9cb201/07-reflections/summand-graph-fermat-zeckendorf.md) for separating a translational build-up from the small module that governs the eventual orbit. These are research transfers, not new claims about those mathematical objects.

The replay checks 2,560,000 exact internal heights and reproduces the strip counts.

```js
function f(x,a){return Math.abs(x-a);}
function ordered(x,a,b,k){
 const S=a+b;if(k===0||S===0)return x;
 let q=Math.min(k, Math.floor(x/S));x-=q*S;k-=q;
 if(k&&x>b){x=S-x;--k;}
 if(k&&x<a&&b>a){q=Math.min(k,Math.ceil((a-x)/(b-a)));x+=q*(b-a);k-=q;}
 if(k&&(x>=a)&&(k&1))x=S-x;
 return x;
}
function iter(x,a,b,k){
 if(!k)return x;
 return a<=b?ordered(x,a,b,k):f(ordered(f(x,a),b,a,k-1),b);
}
function read(x,a,b,j){const y=iter(x,a,b,j>>1);return j&1?f(y,a):y;}
let checks=0;
for(let a=0;a<20;a++)for(let b=0;b<20;b++)for(let x=0;x<80;x++){
 let y=x;
 for(let j=0;j<80;j++){if(read(x,a,b,j)!==y)throw Error(JSON.stringify({a,b,x,y,j}));y=f(y,j&1?b:a);checks++;}
}
function audit(lim,M){
 const s=new Uint8Array(lim+1),p=[];
 for(let j=2;j<=lim;j++)if(!s[j]){p.push(j);for(let q=j*j;q<=lim;q+=j)s[q]=1;}
 const last=[null,null,null],counts=[0,0,0],sizes=[0,0,0];
 let a=new Uint16Array(M+1),b=new Uint16Array(M+1);
 for(let k=2;k<p.length;k++){
  b[0]=(p[k]-p[k-1])/2;
  for(let j=0;j<Math.min(k-2,M);j++)b[j+1]=Math.abs(b[j]-a[j]);
  [a,b]=[b,a];const n=Math.min(M+1,k-1);
  for(let j=0;j+3<n;j++){
   let v=a[j],w=a[j+1];
   if(v===w||a[j+2]!==v||a[j+3]!==w||(j>0&&a[j-1]===w))continue;
   let t=j+4;while(t<n&&a[t]===((t-j)&1?w:v))t++;
   let hot=+(v>1)+ +(w>1),L=t-j;counts[hot]++;sizes[hot]+=L;
   if(!last[hot]||L>last[hot].L)last[hot]={L,v,w,prime:p[k],j};
  }
 }
 return {end:p.at(-1),counts,sizes,last};
}
const r={checks,audit:audit(610000,96)};if(r.checks!==2560000||r.audit.end!==609997||r.audit.counts.join()!=='261482,8617,1005'||r.audit.last[2].prime!==114553||r.audit.last[2].L!==10)throw Error('census');console.log(r);
```
