universal mixed radix fast fourier transform FFT c++ source code radix-2 radix-3 radix-4 radix-5 radix-7 radix-11 created 29.6.2017

double (*tab)[10];

author copyright marcin matysek (r)ewertyn.PL

[marcin.rewertyn@gmail.com](mailto:marcin.rewertyn@gmail.com)

open-source

# A mixed-radix FFT and its inverse, step by step

How does a sample at index 3 contribute to frequency bin 1? This C++ program lets a student follow it from the input array through a small DFT, a complex rotation, a second butterfly and the final permutation. The same file contains the direct DFT, the forward FFT and the inverse FFT. The historical declaration `double (*tab)[10]` above denotes a pointer to an array of ten doubles. The v2 routines operate on an array of `std::complex<double>`. [Read the v2 source][v2].

The mathematics follows the Cooley–Tukey factorization. The teaching contribution is the way the implementation exposes the arithmetic. The code constructs roots of unity with `cos` and `sin` and reuses them from tables. For radix 5, you can read the five weighted sums side by side. For radix 97, you can follow the same idea in two nested loops. The separate reordering routine makes it possible to inspect exactly where each frequency bin lands. [Cooley and Tukey, 1965][paper] · [Radix-5 sums][five] · [Generic sums][generic].

## Trace six samples by hand

Set `fi = 0` and take one turn around the unit circle in six samples, `x[n] = exp(2πin/6)`. This signal contains exactly one positive-frequency tone. Its peak belongs in bin 1.

1. **Factor the length.** For `N = 6`, `radix_base` selects stages 3 and 2, in that order. The first-stage stride is `6 / 3 = 2`. [Factor selection][planner].
2. **Read the two three-point DFTs.** The first group takes samples `0, 2, 4`. The second takes `1, 3, 5`. Their local bin-1 values are `3` and `3 exp(iπ/3)`. Each odd-indexed sample is the corresponding even-indexed sample rotated by `π/3`. [First radix-3 stage][three].
3. **Combine the groups.** For this bin, the next stage multiplies the second value by the twiddle factor `exp(−iπ/3)`. The two values are now both 3. The radix-2 sum gives 6 and the difference gives 0. The forward routine then scales by `2/N`, so the peak has value 2. [Radix-2 combination][two] · [Forward scaling][fscale].
4. **Read the bins in frequency order.** Write the natural bin index as `k = a + 3b`, with `a` from 0 to 2 and `b` from 0 to 1. Its raw slot is `2a + b`. Bin 1 therefore lives in slot 2. `fun_inverse_table_FFT` gathers raw slots `0, 2, 4, 1, 3, 5` into natural order. It builds this map from the stage list and copies the complex values through a temporary array. [Index permutation][perm].
5. **Recover the input.** Apply the inverse FFT to the ordered spectrum, then apply the permutation again. Sample 0 comes back to `1 + 0i` within floating-point rounding.

To reproduce the trace, replace the demonstration `main()` in a working copy of the v2 file with this one. Set a breakpoint before and after the first permutation to see the peak move.

```cpp
int main() {
    constexpr int N = 6;
    const double tau = 2.0 * std::acos(-1.0);
    std::complex<double> x[N];
    for (int n = 0; n < N; ++n) {
        x[n] = std::polar(1.0, tau * n / N);
    }

    fi = 0.0;
    fun_fourier_transform_FFT_mixed_radix(N, x);
    fun_inverse_table_FFT(N, x);
    std::cout << "X[1] = " << x[1] << '\n';

    fun_inverse_fourier_transform_FFT_mixed_radix(N, x);
    fun_inverse_table_FFT(N, x);
    std::cout << "x[0] = " << x[0] << '\n';
}
```

## Length, phase and normalization

The supplied demo uses `N = 120` and prints stages `5 × 4 × 3 × 2`. For `int N > 1`, the planner can factor any length whose prime factors are all at most 97 and exclude 11. The planner also groups pairs of factors of 2 into radix 4. For example, `221 = 17 × 13` works. The radix-11 routines and the missing planner branch are documented below. [Demo length][demo] · [Planner][planner].

For a supported length and phase `φ = fi` in radians, the ordered forward spectrum and its matching inverse are

$$
X[k]=\frac{2}{N}e^{-i\varphi}\sum_{n=0}^{N-1}x[n]e^{-2\pi i kn/N},
\qquad
x[n]=\frac{1}{2}e^{+i\varphi}\sum_{k=0}^{N-1}X[k]e^{+2\pi i kn/N}.
$$

With `fi = 0`, compare this spectrum against `(2.0 / N) * numpy.fft.fft(x)`. The two multipliers in the C++ pair have product `1/N`, so the round trip has unit gain. A constant unit input gives `X[0] = 2`. To teach the common unscaled-forward convention, use a forward multiplier of 1 in both the FFT and reference DFT and an inverse multiplier of `1/N`. [DFT scaling][dftscale] · [Inverse scaling][iscale] · [NumPy conventions][numpy].

`fi` rotates every forward bin by the **same angle**. A circular delay of `d` samples calls for the bin-dependent multiplier `exp(−2πikd/N)`. One way to see the difference is to compare the rotations at bins 1 and 2. [Forward phase][phase] · [Inverse phase][iphase].

## From a bin number to hertz

The author's original working note is reproduced here.

    //assumption: if N==signal period in table tab[] then resolution = 1 Hz but N=2^b;
    //when we have signal period 22000 Hz and N=2^15=32768 then MAYBE
    //the fundamental frequency is 0,671 Hz
    //that means that in F(1) is 1*0,671 Hz =0,671 Hz
    //in F(2) is 2*0,671 Hz =1,342 Hz
    //in F(9) is 9*0,671 Hz =6,039 Hz
    //in F(30) is 30*0,671 Hz =20,13 Hz that means in F(30) we will see what value has our signal in 20,13 Hz

Read 22,000 Hz as the **sampling rate** $F_s$. The spacing between DFT bins is $\Delta f=F_s/N$. It equals 1 Hz when the record duration $N/F_s$ is one second. A mixed-radix transform can use other lengths besides powers of two. The fundamental frequency of a periodic input depends on the signal itself.

For `Fs = 22000 Hz` and `N = 32768`, use the unrounded spacing `0.67138671875 Hz` before multiplying by the bin index. Multiplying the rounded spacing `0.671` explains the original values `6.039` and `20.13`. The entries below are bin-center frequencies. The complex coefficient at each bin gives magnitude and phase.

| Bin `k` | Frequency `k × Fs / N` |
| ---: | ---: |
| 1 | 0.67138671875 Hz |
| 2 | 1.3427734375 Hz |
| 9 | 6.04248046875 Hz |
| 30 | 20.1416015625 Hz |

## Experiments and applications

- **Find two tones in audio or vibration data.** At `Fs = 1200 Hz`, a 120-sample record has 10 Hz bin spacing. Generate a real 50 Hz cosine and add a 180 Hz cosine of amplitude 0.4. The positive peaks are in bins 5 and 18. The corresponding negative-frequency bins are 115 and 102.
- **Filter and reconstruct.** In the same example, set bins 18 and 102 to zero after the forward permutation. Run the iFFT and its permutation. Compare each recovered sample with the original 50 Hz cosine. This shows why both members of a conjugate pair matter for real signals.
- **Study the cost of a stage.** A generic radix-`r` stage evaluates `N/r` small DFTs, each with `r` outputs and `r` terms per output. Its arithmetic cost is `O(Nr)`. Keeping radices bounded gives the familiar `O(N log N)` bound across the FFT stages. The demo also runs a quadratic reference DFT and quadratic comparisons, so timing the whole program measures those as well. [Generic kernel][generic] · [Reference DFT][dft].

## Run the supplied demo

The following commands run from the repository root in PowerShell with MinGW-w64 GCC. `-O0 -g` keeps the steps easy to inspect in a debugger. `-DNO_PAUSE` disables the interactive pauses. Run in a scratch directory because the demo opens `1.txt` and `2.txt` for writing. It generates its own signal. The separate read of `11.txt` fills a table unused by the transforms. [Demo file handling][files].

```powershell
g++ -std=gnu++17 -O0 -g -DNO_PAUSE "universal mixed radix iFFT radix-2 to 97 v2.cpp" -o fft-demo.exe
New-Item -ItemType Directory -Force fft-demo-output | Out-Null
Push-Location fft-demo-output
try { ..\fft-demo.exe } finally { Pop-Location }
```

## Known issues in the v2 source

| Where | What happens and how to address it |
| --- | --- |
| [`radix_base`, lines 1891–1902][missing11] | The divisor list jumps from 13 to 7, although the FFT contains radix-11 branches. Lengths 11, 22 and 121 are rejected. Add 11 to the planner and exercise both a single radix-11 stage and a mixed length. |
| [Planner failure][unsupported], [forward scaling][fscale] and [inverse scaling][iscale] | An unsupported length prints a message and returns zero stages. The FFT skips its butterflies but still multiplies the input by `2/N`. The inverse still multiplies by `0.5`. For a unit impulse at index 0 with `N = 11`, the direct DFT gives `2/11` in every bin. The FFT gives zero in bin 1. Return an explicit failure before changing the buffer. |
| [Stage buffer][stagebuf] and [factorization loop][zero] | For `N = 0`, `fmod(0, 97)` stays zero and the loop writes past the 100-element stage buffer. Validate the length before allocation or factorization. Also handle `N = 1` explicitly if phase is enabled. With zero stages the FFT omits the phase rotation that its reference DFT applies. |
| [Reference DFT, lines 499–500][dftangle] | `i*j` is evaluated as an `int` before the angle becomes floating point. With 32-bit `int`, the product can overflow starting at `N = 46342`. Widen an operand before multiplying. |
| [Forward comparison][check] and [inverse comparison][icheck] | The demo counts matches between any pair of indices. Equal values and permuted bins can pass, and the forward threshold is only `N/2` matches. Compare complex values at the same index and report the maximum absolute error for both the spectrum and the reconstructed samples. |
| [Stream close][close] and [later write][write] | `main()` closes `file3` before the inverse diagnostic writes to it. Those lines appear on the console but are lost from `1.txt`. Close the stream after the last write. |
| [Windows header][header] and [runtime-sized arrays][vla] | The file includes `conio.h` and uses arrays such as `w[flag1]`. MinGW-w64 GCC 15.1 compiled the GNU++17 build. Strict `-std=c++17 -pedantic-errors` rejected the arrays in all four generic kernels. Removing the unused header and using standard storage would make the example easier to build on other platforms. |

The three entries in `BUGS.txt` are historical. The v2 source already uses `delete[] tab2` in the DFT and `w[3]` for the fourth radix-5 input in both directions. [Bug history](./BUGS.txt) · [DFT deletion][fixeddelete] · [Forward weight][fixed5] · [Inverse weight][ifixed5].

**Numerical check.** On Windows with GCC 15.1, the ordered FFT was compared against an independent direct DFT using deterministic complex samples at `fi = 0` and `fi = 0.37`. The check covered 84 accepted lengths from 2 to 9409, every bin for tested lengths up to 600 and 11 selected bins for each larger length. The largest checked forward error was below `2.1e-14`. The inverse round trip was checked at every sample, with maximum error below `9.7e-14`.

## Worksheets and license

The original worksheets let students follow the calculations cell by cell. [Four inverse-transform methods in OpenOffice][ods] · [Original ODS download][oldods] · [Radix-2 DIT spreadsheet][xlsx].

The repository includes the [MIT license](./LICENSE) and [the author's additional notices](./COPYING.txt).

[v2]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp
[paper]: https://doi.org/10.1090/S0025-5718-1965-0178586-1
[numpy]: https://numpy.org/doc/stable/reference/routines.fft.html#normalization
[ods]: ./special/inverse%20fourier%20transform%20iDFT%20ifft%204%20methods%20in%20open%20office%20%20%20something%20extra.ods
[oldods]: http://www.mediafire.com/file/hyz4dbski4w00pb/inverse+fourier+transform+iDFT+ifft+4+methods+in+open+office+++something+extra.ods
[xlsx]: http://www.mediafire.com/file/59bpnci966ulec9/DFT+FFT+RADIX-2+DIT+algorytm+Transformacja+Fouriera+analitycznie+v3.4.xlsx
[five]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L2084-L2089
[generic]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1627-L1679
[planner]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1765-L1951
[three]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1980-L2007
[two]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1272-L1308
[fscale]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1238-L1247
[perm]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1690-L1761
[demo]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L148-L152
[dftscale]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L506-L513
[iscale]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L2968-L2977
[phase]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1956-L1969
[iphase]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L3417-L3430
[dft]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L484-L514
[files]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L125-L141
[missing11]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1891-L1902
[unsupported]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1927-L1951
[stagebuf]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L535-L541
[zero]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1765-L1782
[dftangle]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L491-L501
[check]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L281-L313
[icheck]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L443-L456
[close]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L403-L410
[write]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L450-L457
[header]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L28-L35
[vla]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L1627-L1631
[fixeddelete]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L507-L513
[fixed5]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L2069-L2080
[ifixed5]: ./universal%20mixed%20radix%20iFFT%20radix-2%20to%2097%20v2.cpp#L3530-L3541
