"""Exact finite west-clock tree for Rule 30. Requires a GCC/Clang C++17 compiler."""
import os
import pathlib
import shlex
import subprocess
import tempfile

SOURCE = r"""
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>

using W = std::uint32_t;
using I = std::int64_t;
constexpr int limit = 65821412;
I margin = 0, max_front = 0;
int leaves = 0, forks = 0, next_doubles = 0;

void require(bool test) {
    if (!test) std::abort();
}

struct Image { W word, toggle; };

Image packed(W a, W b, unsigned p) {
    const W mask = W(-1) >> (32-p);
    W u = a ^ b, v = b ^ mask;
    // Inclusive scan of affine maps z -> u_i ^ (v_i & z).
    for (unsigned s = 1; s < 32; s *= 2) {
        u ^= v & (u << s);
        v &= v << s;
    }
    const W z = u >> (p-1);
    W x = (u << 1) & mask;
    if (b) x ^= (b ^ (b-1)) & (W(0)-z);
    return {x, b ? 0U : z};
}

unsigned wait_time(W b, unsigned p, I h) {
    unsigned phase = unsigned(h & (p-1));
    W shifted = b >> phase;
    return 1 + (shifted ? __builtin_ctz(shifted) :
                p-phase + __builtin_ctz(b));
}

void control(W a, W b, unsigned p, I h) {
    Image actual = packed(a,b,p);
    W x = 0, word = 0;
    auto tick = [&](unsigned t) {
        x = ((a>>t)&1) ^ (x | ((b>>t)&1));
    };
    if (b) for (unsigned t=0; t<p; ++t) tick(t);
    W start = x;
    for (unsigned t=0; t<p; ++t) {
        word |= x << t;
        tick(t);
    }
    require(word == actual.word && (x^start) == actual.toggle);
    if (b) {
        unsigned w = 1;
        while (!((b >> ((h+w-1)%p))&1)) ++w;
        require(w == wait_time(b,p,h));
    }
}

void walk(int d, W a, W b, unsigned p, I h) {
    W mask = W(-1) >> (32-p);
    while (d < limit) {
        ++d;
        Image out = packed(a,b,p);
        W x = out.word;
        h += b ? wait_time(b,p,h) : 1;
        margin = std::max(margin, 100*h - I(201)*d);
        if (!b) {
            require(p < 32);
            if (out.toggle) {
                std::printf("double depth=%d period=%u\n",d,p*2);
                x |= (x ^ mask) << p;
                p *= 2;
                mask = W(-1) >> (32-p);
            } else {
                std::printf("fork depth=%d period=%u\n",d,p);
                ++forks;
                walk(d,0,x,p,h);
                x ^= mask;
            }
        }
        a = b;
        b = x;
    }
    require(p == 32);
    ++leaves;
    max_front = std::max(max_front,h);
    control(a,b,p,h);
    next_doubles += packed(a,b,p).toggle;
    std::printf("leaf=%d h=%lld a=%08x b=%08x\n",leaves,(long long)h,a,b);
}

int main() {
    std::mt19937 rng(302026);
    for (unsigned p=1; p<=32; p*=2) {
        W mask = W(-1) >> (32-p);
        if (p<=8) for (W a=0;a<=mask;++a)
            for (W b=0;b<=mask;++b) control(a,b,p,a+b);
        for (unsigned i=0;i<10000;++i) {
            W a = rng() & mask;
            W b = rng() & mask;
            control(a,b,p,i);
            control(a,0,p,i);
            control(a,W(1)<<(i%p),p,i+3);
        }
    }
    walk(0,0,1,1,31);
    std::printf("forks=%d leaves=%d max_front=%lld margin=%lld next_doubles=%d\n",
                forks,leaves,(long long)max_front,(long long)margin,next_doubles);
    require(forks==15 && leaves==16 && max_front==131967410);
    require(margin==131957 && next_doubles==1);
}
"""


def main():
    with tempfile.TemporaryDirectory() as directory:
        path = pathlib.Path(directory)
        src = path / "clock.cpp"
        src.write_text(SOURCE, encoding="ascii")
        exe = path / "clock"
        compiler = shlex.split(os.getenv("CXX", "c++"))
        subprocess.run([*compiler, "-O3", "-std=c++17", str(src), "-o", str(exe)],
                       check=True)
        subprocess.run([str(exe)], check=True)


if __name__ == "__main__":
    main()
