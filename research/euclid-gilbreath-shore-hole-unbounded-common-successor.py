from ctypes import CDLL, c_void_p, c_char_p
from ctypes.util import find_library
from itertools import combinations
lib=CDLL(find_library("z3"))
def bind(name, ret, *params):
    f=getattr(lib,name); f.restype=ret; f.argtypes=params; return f
cfg=bind("Z3_mk_config",c_void_p)()
mk=bind("Z3_mk_context",c_void_p,c_void_p)
evals=bind("Z3_eval_smtlib2_string",c_char_p,c_void_p,c_char_p)
delc=bind("Z3_del_context",None,c_void_p)
def app(f,*args): return "("+f+" "+" ".join(args)+")"
def allowed(x): return app("and",app("<=","0",x,"D"),app("distinct",x,"h"))
def admit(z,a,b):
    inter=[app(op,z,a) for op in ['+','-']]
    return app("and",allowed(z),app("or",*[app("and",allowed(x),app("or",*[allowed(app(op,x,b)) for op in ['+','-']])) for x in inter]))
def wrap(c, z): return app("assert",app("not",app("and",admit(z,"a","b"),admit(z,"c","d"))))
terms=['0','D','(- s 1)','(+ s 1)','(- t 1)','(+ t 1)']
def solve(ids, extra=''):
    query="""(set-logic QF_LIA)
"""+''.join(f"(declare-const {k} Int)\n" for k in ('D','h','s','a','b','c','d'))+"""
(define-fun t () Int (- D s))
(assert (and (<= 1 h) (< (* 2 h) D) (distinct s h) (< (- D h) (* 2 s)) (< (* 2 s) D)
    (<= 0 a D) (<= 0 b D) (<= 0 c D) (<= 0 d D)))
"""+''.join(app("assert",f)+"\n" for f in [admit('s','a','b'),app("not",admit('t','a','b')),admit('t','c','d'),app("not",admit('s','c','d'))])+''.join(wrap(None,terms[i])+"\n" for i in ids)+extra+"\n(check-sat)\n"
    z=mk(cfg)
    out=evals(z,query.encode()).decode().strip()
    delc(z)
    return out
if __name__ == "__main__":
    # All below-center holes, without the first-third restriction.
    result = solve((5,))
    print(result)
    assert result == "unsat"
