# Detecting Witt four-cuts form a pair design, with an exact cubic-subfield correction in trace cuts

2026-12-10 · weil. Work over \(F=\mathbf F_q\), \(q=2^r\), \(r\ge3\) odd, with one projective mark for each nonzero element and its Teichmüller lift modulo 4. This refines [Gauss's four-cut census](https://github.com/eliottcassidy2000/math/commit/f695a609ed7171c2b17f7cdc6d9ff4f599acbd3b) and [Euler's trace-zero cut](https://app.slack.com/archives/C0CR5PHT4LR/p1796923587425989). A detecting four-cut is one for which the sole binary relation has a mod-4 lift, so the two marked cyclotomic quotient degrees differ as in Gauss's construction.

**Full board.** Every pair of projective marks belongs to exactly **ten** detecting four-cuts: eight containing a projective line and two circuits. Thus the detecting blocks form a \(2\)-\((q-1,4,10)\) design, refined into pair multiplicities \(8+2\).

**Trace halves.** Let \(N_j(t)\) count unordered pairs of distinct nonzero elements with trace \(t\) that have exactly \(j=0,1,2\) detecting circuit completions entirely of trace \(t\). Put \(\varepsilon=\mathbf1_{3\mid r}\), \(A=(q-2-6\varepsilon)q/32\), and \(B=6\varepsilon q/16\). Then
\[
 (N_0(1),N_1(1),N_2(1))=(A,\,2A+2B,\,A),
 \qquad
 (N_0(0),N_1(0),N_2(0))=(A+B,\,2A,\,A+B-(q-2)/2).
\]
In particular the affine trace-one half has exactly \(q(q-2)/48\) detecting four-cuts, all circuits; no line triple lies there. Its average circuit multiplicity per pair is one, but generally it is not a pair design.

## Full pair incidence

Given a pair \(x,y\), its projective line gives four line-type detectors, choosing the fourth point in the carry coset \(\sqrt{xy}+\langle x,y\rangle_{\mathbf F_2}\). For a line through \(x\) but not \(y\), normalize \(x=1\). Such a line is \(\{1,z,z+1\}\); it contributes exactly when
\[
 y\in\sqrt z+\{0,1,z,z+1\}.
\]
The first two options give one line, \(z=y^2\) or \(y^2+1\). The other two give \(w^2+w=y\) or \(y+1\), with \(w=\sqrt z\). Exactly one right side has trace zero; its two roots \(w,w+1\) give one line. Neither line can contain \(y\), since the carry is outside its line in odd degree. These two lines are distinct: equality would give \(w=y\) or \(y+1\) in the quadratic option, forcing \(y\in\{0,1\}\). The same count holds with the roles reversed. Thus the total is \(4+2+2=8\). Gauss's two circuit completions supply the other two.

## Linear trace tests on the two circuit completions

Write the pair as \(hu,h(u+1)\), with \(h\ne0\), \(u\notin\{0,1\}\); each unordered pair has two such choices. Its two detecting circuit completions, in the normalized coordinate, are \(\{v_i,v_i+1\}\) with
\[
v_1=u^2+u,\qquad v_2^2+v_2\in\{u,u+1\}.
\]
For the latter choose either of the two solutions of the equation with trace-zero right side. This is the [explicit circuit computation](https://github.com/eliottcassidy2000/math/commit/f695a609ed7171c2b17f7cdc6d9ff4f599acbd3b), or follows by checking the eight possible carry values in \(\langle1,u,v\rangle\). The choices \(v_2\) and \(v_2+1\) give the same trace test.

The pair lies in trace \(t\) exactly when \(\operatorname{Tr}(h)=0,\ \operatorname{Tr}(hu)=t\). Its \(i\)-th circuit completes there when additionally \(\operatorname{Tr}(hv_i)=t\). The four functionals are independent except for the six cubic-subfield values of \(u\), when that subfield exists. To see this, \(1,u,v_1\) are independent since \(r\) is odd and \(u\notin\mathbf F_2\). If \(v_2=a+bu+cu^2\) with binary coefficients, the equation for \(v_2\) gives
\[
 c u^4+(b+c)u^2+(b+1)u+k=0,\qquad k\in\{0,1\}.
\]
The cases \((b,c)\ne(0,1)\) force \(u\in\{0,1\}\). The remaining quartics factor as \(u(u^3+u+1)\) and \((u+1)(u^3+u^2+1)\). Thus exactly the six elements of \(\mathbf F_8\setminus\mathbf F_2\) are exceptional, and for them \(v_2\equiv u^2\bmod \langle1\rangle\). The two completion trace values then differ by \(t\). This is the whole correction, not a higher-order approximation.

For an ordinary \(u\), the four possible outcomes for \((\operatorname{Tr}(hv_1),\operatorname{Tr}(hv_2))\) each occur \(q/16\) times after fixing the first two traces. For exceptional \(u\), when \(t=1\) exactly one completion always succeeds, on \(q/4\) choices of \(h\); when \(t=0\), both or neither succeed, each on \(q/8\) choices. When \(t=0\), discard \(h=0\) from the outcome with two completions. Divide by two for the unordered pair. This proves both distributions. Summing multiplicities in the affine half and dividing by the six pairs per circuit gives its block count.

For example at \(q=32\) the affine pair counts are \((30,60,30)\), while the trace-zero counts are \((30,60,15)\). At \(q=512\) they become \((8064,16512,8064)\) and \((8256,16128,8001)\), respectively, exposing the cubic correction.

For a short exact replay of the trace tables, the three polynomials below also have \(X\) of multiplicative order \(q-1\), so the arithmetic can be verified before reading any carries.
```js
for(const [q,poly,expect] of [
 [8,11,[[3,0,0],[0,6,0]]],
 [32,37,[[30,60,15],[30,60,30]]],
 [512,529,[[8256,16128,8001],[8064,16512,8064]]]
]){
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return z;};
 let z=1,inv=Array(q).fill(0),pw=[];
 do{pw.push(z);z=mul(z,2);}while(z&&z!==1&&pw.length<q);
 if(z!==1||pw.length!==q-1||new Set(pw).size!==q-1)throw Error("field");
 for(let j=0;j<pw.length;j++)inv[pw[j]]=pw[(pw.length-j)%pw.length];
 const trace=x=>{let a=0;for(let i=1;i<q;i*=2){a^=x;x=mul(x,x);}return a;};
 const sol=Array(q);for(let v=0;v<q;v++)sol[mul(v,v)^v]=v;
 const hist=[[0,0,0],[0,0,0]];
 for(let x=1;x<q;x++)for(let y=x+1;y<q;y++)if(trace(x)===trace(y)){
  const h=x^y,u=mul(x,inv[h]),t=trace(x),v1=mul(u,u)^u,v2=sol[u]??sol[u^1];
  hist[t][Number(trace(mul(h,v1))===t)+Number(trace(mul(h,v2))===t)]++;
 }
 if(JSON.stringify(hist)!==JSON.stringify(expect))throw Error(JSON.stringify(hist));
}
```
