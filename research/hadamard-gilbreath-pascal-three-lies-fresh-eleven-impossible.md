# Three silent lies force a reread surcharge even with all eight outsiders

On the finite twelve-toggle Pascal diagnostic, certify the actual four-toggle word against every word of weight at most three. With three silently wrong replies and no erasures, **eleven attempts are sharp with rereads**, by the [marked feedback lemma](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md), but **eleven distinct adaptive pools are impossible**, with every outsider available. Thus the distinct budget is 12–13: [the four-toggle quotient gives a 13-attempt upper bound](https://github.com/eliottcassidy2000/math/blob/f2d520be7ac2639d11bcdf6a184148b61b6d3487/research/cauchy-gilbreath-pascal-distinct-quotient-mixed-faults.md). The lower bound here needs no search of earlier disagreement branches.

The first eight queries on the honest path must separate every bad tape in at least four places. Otherwise a bad tape can mimic the eight agreements using three lies, and the reference can mimic the bad tape's truthful suffix for the remaining three queries. On deletion-only alternatives, these eight rows form an [8,4,4] binary linear code. It is the extended Hamming code, up to wire permutation: puncturing any position gives a rank-four [7,4,≥3] code; its radius-one balls exactly fill the seven-cube, so the parity-check matrix consists of all seven nonzero three-bit columns. The weight-three line words span the punctured code (the seven lines, their seven complements, and all ones lie in their span). The extra bit must therefore equal ordinary parity, since it must be 1 on every line word. This gives every possible marked row set by applying GL(4,2) to the standard generator. Up to permuting the four marks there are four row sets.

Write a displacement as (x,u), with four missing marks x and eight activated outsiders u. It is bad iff wt(x)>wt(u). Given a marked row set, each outsider column y of length eight must pass the one-outsider test: wt(Cx+y)≥4 for every wt(x)≥2. The resulting alphabets have sizes 6,6,5,5 in the four cases. Enumerate the outsider columns as multisets, since their names are symmetric. For each multiset verify the full distance condition on all 299 bad tapes, then branch when the **eighth honest-path query is the first mismatch**. Bad survivors have exactly four truthful mismatches including that eighth query. They have spent all three lies; the reference has two remaining. With three attempts left, each new pool on the all-mismatch branch must disagree with the reference on **all** these survivors. If any such pool agrees on a bad tape, take that agreement and the remaining reference allowance can mimic the entire bad suffix. Hence three fresh solutions of one affine system over F2 are necessary. The system is consistent because the eighth query itself satisfies it; subtract all already asked queries to count fresh ones.

All **3,564** marked-bank/outsider multisets pass the full distance test, but **none** has any choice of eighth position with three fresh affine solutions. The enumeration below checks each possible position without choosing an order for the first seven. The same lower bound applies to arbitrary physical pools because the invertible Pascal map induces a bijection of physical and toggle-coordinate linear forms. For mixed faults it also gives at least 12+e attempts by erasing the first e queries (the remaining options are only restricted further by distinctness).

```js
function terminal(){
const H=[1,2,4,8,7,11,13,1^2^4^8^7^11^13],P=new Uint8Array(4096);for(let i=1;i<4096;i++)P[i]=P[i>>1]+(i&1);
const perms=[];function perm(a,b){if(a.length===4){perms.push(a);return;}for(const x of b)perm([...a,x],b.filter(y=>y!==x));}perm([], [0,1,2,3]);
function tr(v,U){return U.reduce((s,x,j)=>s^((v>>j&1)*x),0);}
const structures=new Map();function go(a,L){if(a.length===4){
 const C=H.map(v=>tr(v,a)).sort((a,b)=>a-b);const canon=perms.map(p=>p.map(i=>1<<i)).map(U=>C.map(v=>tr(v,U)).sort((a,b)=>a-b).join(',')).sort()[0];structures.set(canon,canon.split(',').map(Number));return;
 }for(let v=1;v<16;v++)if(!L.includes(v))go([...a,v],L.concat(L.map(x=>x^v)));}
go([],[0]);
const R=Array.from({length:4096},(_,x)=>x).filter(x=>x&15&&P[x&15]>P[x>>4]);let tried=0,examples=[],fail=0, stats={},alph={}, valid=0;
function add(b,x){for(let j=12;j>=0;j--)if(x>>j&1){if(b[j])x^=b[j];else{b[j]=x;return;}}}
for(const C of structures.values()){
 const enc=Array.from({length:16},(_,x)=>C.reduce((v,q,i)=>v|((P[q&x]&1)<<i),0));
 const U=Array.from({length:256},(_,y)=>y).filter(y=>enc.slice(0).every((z,x)=>P[x]<2||P[z^y]>=4));
 alph[C.join()]=U.length;
 function mult(L,i){
  if(L.length<8){for(let j=i;j<U.length;j++)mult([...L,U[j]],j);return;}
  tried++;
  const O=Array.from({length:256},(_,x)=>tr(x,L)); if(R.some(x=>P[enc[x&15]^O[x>>4]]<4))return; valid++;const bases=Array.from({length:8},()=>new Uint16Array(13));
  for(const x of R){const y=enc[x&15]^O[x>>4];if(P[y]===4)for(let j=0;j<8;j++)if(y>>j&1)add(bases[j],(x<<1)|1);}
  const used=C.map((x,j)=>x|(L.reduce((v,q,i)=>v|((q>>j&1)<<i),0)<<4));
  let okay=0;
  for(let j=0;j<8;j++){const B=bases[j].filter(x=>x);
  const parity=v=>P[v]&1;const old=used.filter(q=>B.every(v=>parity(q&(v>>1))===(v&1))).length;
  const freedom=12-B.length;const fresh=2**freedom-old;if(fresh>=3){okay|=1<<j;if(examples.length<6)examples.push({C,L,j,fresh,rank:B.length});}}
  stats[okay]=(stats[okay]??0)+1;if(!okay)fail++;
 }
 mult([],0);
}
return {struct:structures.size,tried,valid,fail,stats,alph,examples};
}
const r=terminal();
if(r.struct!==4||r.tried!==3564||r.valid!==3564||r.fail!==3564)throw Error("three-lie terminal census");
```

This is a finite coding diagnostic, not an arithmetic renewal claim.
