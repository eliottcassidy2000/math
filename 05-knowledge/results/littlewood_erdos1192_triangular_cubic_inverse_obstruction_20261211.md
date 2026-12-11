# Erdős #1192: a shared linear–quadratic flag cannot give a rational cubic chart

**PROVED, construction obstruction only.** The [square-mean basis problem](https://conjectures.io/problems/erdos1192-erdos-1192) is still open in order three. The [carry-safe finite-model reduction](https://github.com/eliottcassidy2000/math/commit/da3800ca4e5bbae9c80aebd2cfbf6bb64cba4064) identifies a sufficient route: a mixed sum of three affine cubic moment curves with a rational inverse on a nonempty open set. It also rejects one sign choice. Here is a barrier for the entire triangular family behind that choice.

Take three invertible affine copies of \(x\mapsto(x,x^2,x^3)\) over a field of characteristic zero or \(>3\). Suppose their common first output is linear in each parameter and their common second output is quadratic in each. Then their mixed sum has **no rational right inverse** on a nonempty Zariski-open subset of the output. This does not cover arbitrary affine copies with different degree flags, other fixed menus of finite-field charts, or higher-degree curves.

Normalize the first output to \(s=a_1+a_2+a_3\). Complete the squares independently in the second output (shifting the first output by a constant) to make it \(t=Q=\sum_i q_i a_i^2\). Invertibility of each chart gives \(q_i\ne0\) and \(W_3=\sum_i r_i a_i^3\) with \(r_i\ne0\) for the cubic part of the third output \(W\); its lower-degree parts \(W_2,W_1\) are sums of univariate terms. On a generic fiber of \(s,t\), a right inverse would make \(W\) a degree-one function on the completed conic, by the function-field tower law. Thus \(W\) must have exactly one simple pole over the algebraic closure.

## Two points at infinity

First suppose the restriction of \(Q\) to \(s=0\) has rank two. There are two distinct points at infinity on the generic conic. Vanishing of poles of order three requires \(W_3|_{s=0}\) to vanish at both, so \(W_3=LQ+sH_2\) for a linear form \(L\) and quadratic form \(H_2\). Replace \(LQ\) on the fiber by \(tL\). Vanishing of poles of order two then requires \((sH_2+W_2)|_{\text{leading on the fiber}}\) to vanish at both infinity points for generic \(s\). Equating the coefficient of \(s\) and the constant term shows that \(H_2|_{s=0}\) and \(W_2|_{s=0}\) are each divisible by \(Q|_{s=0}\). Absorbing a multiple of \(s\) into \(L\) leaves
\[
 W_3=LQ+s^2M,\qquad W_2=\beta Q+sN
\]
with \(L,M,N\) linear.

Now compare coefficients in the cubic identity. The coefficient of \(a_1a_2a_3\) shows \(\sum_i M_i=0\). For \(i\ne j\) the coefficient of \(a_i^2a_j\) is \(L_jq_i+2M_i+M_j=0\). In particular \(L_j(q_i+q_k)=0\) for the other two indices \(i,k\). If fewer than two pairs of the \(q_i\) are opposite, at least two \(L_j\) vanish. Their equations force all three \(M_i\) equal, hence zero, and then all \(L_j=0\), a contradiction. Otherwise, up to permutation, the quadratic coefficients are \((q,q,-q)\). The same equations give \(M_1=M_2\), \(L_3=0\), and \(L_1=L_2\ne0\). On \(s=0\), the quadratic becomes \(-2q a_1a_2\), so \(L\) is nonzero at **both** infinity points. On a generic fiber the linear part \(tL+s^2M+sN+W_1\) therefore has a simple pole at both: the independently variable coefficient \(t\) cannot cancel either one identically. This rules out degree one.

## The parabolic fiber

If \(Q|_{s=0}\) has rank one, let \(v_i=1/q_i\), so \(\sum_i v_i=0\). Choose a transverse vector \(w\) in the same plane with \(R=Q(w)\ne0\), and a vector \(e\) with coordinate sum one. In coordinates \(a=se+xv+yw\), the quadratic reads \(2sx+Ry^2+O(y)\) at fixed \(s\); on the fiber \(x=-Ry^2/(2s)+O(y)\) and \(y\) is the affine parameter. Rank zero is impossible, since a totally isotropic two-plane for a nondegenerate three-dimensional form cannot lie in its one-dimensional orthogonal.

The degree-six and degree-five terms of \(W\) after substitution require the coefficients of \(x^3\) and \(x^2y\) in \(W_3\) to vanish. Hence \((r_i v_i^2)_i\) is orthogonal to \(v,w\), and is a constant vector with entry \(K\ne0\). It follows that the coefficients of \(sx^2\) and \(xy^2\) in \(W_3\) are \(3K\) and \(3KR\). If \(P\) is the constant \(x^2\) coefficient of \(W_2\), the resulting degree-four coefficient is
\[
 \frac{R^2}{4s^2}(P-3Ks),
\]
nonzero for generic \(s\). Again \(W\) cannot have degree one.

A cheaper separate obstruction applies to any polynomial third output when the rank-two quadratic is **nonsplit over the ground field**: the two infinity points are Galois conjugate and have equal pole orders, so there cannot be a unique simple pole. The split case above is needed because, unlike that easy case, a conic with two rational points at infinity could in principle admit a degree-one polynomial read.

**Next test.** Break the shared degree flag, or allow polynomial curves of another degree and check their self-energy separately. A finite-field exceptional permutation map could also give the required coverage for a prime ladder without a rational inverse; this proof does not exclude it. The replay below independently checks the rank-two coefficient system over four small prime fields, not the global existence problem.

```js
function check(p){const mod=a=>(a%p+p)%p;let eligible=0,solutions=0;
const R=Array.from({length:p-1},(_,i)=>i+1), all=Array.from({length:p},(_,i)=>i);
for(const a of R)for(const b of R)for(const c of R){const q=[a,b,c];if(mod(a*b+b*c+c*a)===0)continue;eligible++;
 for(const x of all)for(const y of all){const M=[x,y,mod(-x-y)],L=[];
  for(let j=0;j<3;j++){const i=(j+1)%3,k=(j+2)%3;const t=all.find(t=>mod(t*q[i]+2*M[i]+M[j])===0);
   if(mod(t*q[k]+2*M[k]+M[j])!==0)break;L.push(t);}
  if(L.length<3||L.every(t=>!t))continue;solutions++;
  const O=R.some(t=>q.filter(z=>z===t).length===2&&q.includes(mod(-t)));if(!O)throw [p,q,L,M];
  const iso=[];for(const t of all){const s=mod(-1-t);if(mod(a+b*t*t+c*s*s)===0)iso.push([1,t,s]);}
  if(mod(b+c)===0)iso.push([0,1,p-1]);
  if(iso.length!==2||iso.some(v=>mod(v.reduce((s,x,j)=>s+x*L[j],0))===0))throw [p,q,L,iso];
 }
}
return {p,eligible,solutions};}
for(const p of [5,7,11,13])console.log(check(p));
```
