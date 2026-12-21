#include "taph/ds_event.hpp"
#include <iostream>
#include <string>
#include <cmath>
#include <stdexcept>

int main() {
    for (double f : {0.,.61,1.}) {
        taph::DsEventModel model(f,.46,3.8,.29,.71,.37);
        for (int code=0;code<1024;++code) {
            std::string seq;
            for (int i=0;i<5;++i) seq+="CTAG"[(code>>(2*i))&3];
            double all=0,clean=0;
            for (double gc:{.29,.71}) for (int exposed:{0,1}) {
                double a=(gc==.29?.37:.63)*(exposed?f:1-f), b=a;
                for (int i=0;i<5;++i) {
                    const char x=seq[i];
                    const double d=exposed*.46*std::exp(-(x=='C'||x=='T'?i:4-i)/3.8);
                    const bool retained=x=='C'||x=='G';
                    a*=retained?gc*(1-d):1-gc+gc*d;
                    b*=retained?gc*(1-d):1-gc;
                }
                all+=a;clean+=b;
            }
            if (std::abs(model.probability(seq).value()-(1-clean/all))>1.e-12) return 1;
        }
        for (char b:std::string("TCAG")) {
            double p=model.probability(std::string(100000,b)).value();
            if (!(p>=0&&p<=1)) return 2;
        }
        if (model.probability("NTC")) return 3;
    }
    try { taph::DsEventModel invalid(.5,.4,4,.7,.3,.5); return 4; }
    catch (const std::invalid_argument&) {}
    std::cout<<"PASS 3072 GC-mixture posteriors, long inputs, ambiguity and invalid parameters\n";
}
