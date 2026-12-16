# Full-clock returns to a ternary table mark: exact through depth 31

Take the signed full Collatz graph, with table \(m=4n+s\), \(s=\pm1\). The mark at depth \(h\) means \(3^h\mid m\) at the two endpoints; the interior need not carry it. The [earlier full-clock search](https://github.com/eliottcassidy2000/math/blob/4603bdcbfe05a7ab6007e2a07b12c8fb5d5cf3cb/research/collatz-three-power-mark-first-three-return-lengths.md) found no word faster than \(2h-1\) through \(h=23\). An exact meet-in-the-middle test extends the equality to **every \(2\le h\le31\)**. A general lower bound and the full-clock classification are still open.

## A sign-independent automaton with the right clock

Set \(x=m/s\bmod3^h\). There are two shortcut letters:
\[
 E(x)=(x+1)/2,\ \operatorname{cost}(E)=1;\qquad
 O(x)=3(x+1)/2,\ \operatorname{cost}(O)=2 .
\]
A full return cannot end at a skipped, unhalved odd output: its table is \(3m+2s\not\equiv0\bmod3\). Thus this weighted shortcut clock checks all full returns, with no timing ambiguity. A specified word, if it returns 0 to 0 in the modular automaton, occurs on both positive signed rails by CRT between the odd source-table mark and the dyadic parity cylinder. Positivity holds for sufficiently large representatives; nontrivial finite orbit segments can be chosen by avoiding the finitely many seeds giving repeated heights.

The word \(O^{h-2}EO\) has full cost \(2h-1\) and affine numerator \(3^{h-1}x+3^h\), giving the upper bound. This follows directly from the two recurrences below. At \(h=1\) the quickest full return is instead the pair of elementary moves coded by \(O\).

There is also an elementary lower bound valid at arbitrary \(h\). After \(k\) shortcut letters, \(o\) odd, the numerator is \(3^o x+C\) over \(2^k\). Append \(E\) with \(C\mapsto C+2^k\), or \(O\) with \(C\mapsto3C+3\cdot2^k\). At a fixed count of both letters, changing \(OE\) to \(EO\) raises the numerator by \(4\cdot2^k\) before the common suffix, so \(E^e O^o\) maximizes it. At full cost \(t=e+2o\) its carry is
\[
 C_{\max}(e,o)=4\cdot2^e3^o-3^o-3\cdot2^{e+o}.
\]
The coefficient of \(2^t\) is \(4(3/4)^o-3(1/2)^o\): it is 1 at \(o=0\), \(3/2\) at \(o=1,2\), and decreases thereafter. For \(t\ge2\) the exact maximum over words is attained at \(o=1\), and equals \(3\cdot2^{t-1}-3\). A return needs a positive multiple of \(3^h\), hence \(t\ge1+\lceil\log_2(3^{h-1}+1)\rceil\). This size bound alone does not yield \(2h-1\).

## Exact certificate for faster-word exclusion

Write a word \(UW\), taking \(U\) as the longest prefix of cost at most \(h-1\). If the full word has cost at most \(h-1\), directly test it as \(U\). Otherwise \(U\) has cost \(h-2\) or \(h-1\), and any violation of the target bound gives \(W\) cost at most \(h\). A suffix with \(j\) odd letters and carry \(C_W\) can return only if \(3^j\mid C_W\); it requires its midpoint to be
\[
 z_U\equiv-C_W/3^j \pmod{3^{h-j}}.
\]
Store the minimum suffix cost at each such key, grouped by \(j\), then query it from the independently enumerated prefix. This enumerates two short lists, roughly \(\varphi^h\), instead of all \(\varphi^{2h}\) weighted words, and does not assume that the parity sequence is random. At \(h=31\) the 5,702,885 suffix words collapse to 7,913 keys; the two prefix boundary layers contain 2,178,309 words. Neither single short prefixes nor compatible split pairs beat the bound.

~~~js
function check(h) {
  const Q=3**h, cap=h-1, limit=2*h-2, bank=new Map();
  let suffixes=0, boundaryPrefixes=0, found=false;
  function suffix(t,k,o,C) {
    if(t) {
      suffixes++;
      const v=3**o;
      if(C%v===0) {
        const p=Q/v, r=(p-(C/v)%p)%p;
        if(!bank.has(o))bank.set(o,new Map());
        const a=bank.get(o);
        if(t<(a.get(r)??Infinity))a.set(r,t);
      }
    }
    if(t+1<=h)suffix(t+1,k+1,o,C+2**k);
    if(t+2<=h)suffix(t+2,k+1,o+1,3*C+3*2**k);
  }
  suffix(0,0,0,0);
  const reads=[...bank].map(([o,a])=>[Q/3**o,a]);
  const half=y=>(y%2?y+Q:y)/2;
  function prefix(t,x) {
    if(found)return;
    if(t>0&&x===0){found=true;return;}
    if(t>=cap-1){
      boundaryPrefixes++;
      for(const [q,a] of reads)if(t+(a.get(x%q)??Infinity)<=limit){found=true;return;}
    }
    if(t+1<=cap)prefix(t+1,half((x+1)%Q));
    if(t+2<=cap)prefix(t+2,half((3*(x+1))%Q));
  }
  prefix(0,0);
  return {h,found,suffixes,boundaryPrefixes,keys:reads.reduce((c,[,a])=>c+a.size,0)};
}
for(let h=2;h<=31;h++){
 const r=check(h);
 if(r.found)throw Error("faster return at depth "+h);
 if(h>=24)console.log(r);
}
~~~

All quantities in this exact JavaScript replay through depth 31 stay below \(2^{53}\); a larger run should switch to BigInt or overflow-safe modular arithmetic. An absolute-height return with a long legal word is a different problem. No inference from this finite maximum-depth certificate to Collatz convergence is made.
