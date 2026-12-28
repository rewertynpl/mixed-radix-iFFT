# A mixed-radix FFT you can trace by hand

A good first breakpoint is the line that writes the second output of the radix-2 butterfly. Two samples have gone in. One slot now holds their sum, the other their difference. You can stop here, check the two numbers on paper, and then follow those same slots through the rest of the transform. Marcin Matysek wrote out the stages, the complex rotations and the final index permutation so that a student can inspect each operation.

| Open this file | What to look for |
| --- | --- |
| [Forward and inverse FFT](./universal_mixed_radix_fft_ifft_max_radix_97.cpp) | Start here. The first radix-2 butterfly uses `std::complex<double>`, so each product fits on one line. The same file contains the direct DFT, the forward FFT, the inverse FFT and the reordering routine. |
| [“Quicker” forward FFT](./universal_mixed_radix_fft_2_3_4_5_7_11_quicker_version_test.cpp#L1316-L1345) | Read the same butterfly a second time. Here the two columns of `w` hold the real and imaginary parts. You can see the four real products that make up one complex multiplication. |

## Start with two samples and turn the phase knob

Use `N = 2` and input `[1, 3]`. A *butterfly* is the small calculation that reads a group of inputs and writes the group's outputs. In this one, `z[0]` is 1 and `z[1]` is −1 (up to rounding). Watch `w`, `tmp1`, `tmp2` and then `tab` in that order. [Forward radix-2 butterfly](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L2012-L2033).

| At the breakpoint | `fi = 0` | `fi = π/2` |
| --- | --- | --- |
| First-stage weights `w[0]` and `w[1]` | both 1 | both −i |
| Weighted inputs `tmp1` and `tmp2` | 1, 3 | −i, −3i |
| First output, their sum | 4 | −4i |
| Second output, their difference | −2 | 2i |

Here is the implementation detail behind `fi`. The forward routine passes `fi2 = fi` to the **first stage**. Each input of that stage receives the same weight, built from `cos(0 + fi2)` for its real part and `-sin(0 + fi2)` for its imaginary part. The butterfly multiplies its inputs by that weight **before adding them**. Every later sum therefore carries that one rotation. Later stages calculate their own position-dependent weights from the stage indices. You can see this change by comparing the two radix-2 routines. [First-stage dispatch](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L1061-L1078) · [Later-stage weights](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L1319-L1358).

The inverse first stage uses **positive** sine. In the right column, multiplying `[−4i, 2i]` by `i` gives `[4, −2]`. Their sum and difference are `[2, 6]`. The final inverse scale of `0.5` recovers `[1, 3]`. For a general supported length the forward scale is `2.0/N`, which happens to be 1 in this example. The phase changes the complex values while they occupy the same slots. Moving values between slots is a separate step, illustrated below. [Inverse first stage](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L3478-L3499) · [Forward scale](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L1289-L1295) · [Inverse scale](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L3030-L3036).

There is a second way to check this in the same file. The **reference DFT** forms each whole sum, scales it, then applies `phase`. The FFT folds the common rotation into the first butterfly instead. The two placements give the same result because multiplying a sum by a common factor is equivalent to multiplying each term by it. [Reference DFT](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L527-L555).

## Read a larger butterfly one row at a time

In radix 3, label the three weighted inputs `a`, `b` and `c`. The first row adds all three. The second row reads `a + z[1]*b + z[2]*c`. In the third row, the weights on `b` and `c` exchange places. Radix 5 lays out all five output rows in the same way. Read across a row to see which input contributes to one output. Read down a column to see how one input contributes to all outputs. [Three output rows](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L2036-L2063) · [Five output rows](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L2109-L2148).

The code has dedicated butterflies for radices 2, 3, 4, 5, 7 and 11. For larger supported primes through 97 the source gives the complete calculation as nested loops. In the first-stage generic kernel, fix `i9` at one output and follow `j9` through the inputs. Each iteration adds `z[i9*j9] * tmp1[j9]` to that output. This is the row you just read in radix 3, now generated one term at a time. [Generic butterfly](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L2261-L2300).

## Follow six samples through the stages and the permutation

Take `N = 6`, `fi = 0` and one turn around the unit circle, `x[n] = exp(2πin/6)`. This signal has one frequency, so its peak gives you a marker to follow through the array.

1. **Find the groups.** `radix_base` records stages 3 and 2. The first stride is `N / stg[1] = 2`. With `i = 0` the radix-3 butterfly reads slots 0, 2, 4. With `i = 1` it reads 1, 3, 5. [Planner](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L1815-L2009) · [First-stage stride](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L1061-L1078).
2. **Follow one output from each group.** In the even group, the three input angles are 0°, 120° and 240°. The second output row cancels those angles with its three weights, giving `1 + 1 + 1 = 3`. Each odd-group input starts 60° farther around the circle, so that row gives `3 exp(iπ/3)`. The two results land in slots 2 and 3.
3. **Combine the groups.** The next radix-2 butterfly multiplies the odd-group value by `exp(−iπ/3)`. Its two inputs are now 3 and 3. It writes their sum, 6, into slot 2 and their difference, 0, into slot 3. The final forward scale `2/6` leaves a peak of 2 in slot 2. [Radix-2 combination](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L1319-L1358).
4. **Put the bins in order.** Stop in `fun_inverse_table_FFT`. It initializes `tab8` and `tab9` with the indices, then traverses the stage list backwards to build the map. The line `tab11[i] = tab[tab8[i]]` reads the old slot for each new position. A final loop copies the temporary buffer back, so all reads see the original values. [Permutation and copy](./universal_mixed_radix_fft_ifft_max_radix_97.cpp#L1738-L1812).

| Natural bin `i` | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Read raw slot `tab8[i]` | 0 | **2** | 4 | 1 | 3 | 5 |
| Ordered spectrum, up to rounding | 0 | **2** | 0 | 0 | 0 | 0 |

Read the bold column from top to bottom. To fill natural bin 1, the program reads old slot 2 and finds the peak there. Its value stays 2 during the copy. If you run the inverse on the ordered spectrum, call the permutation once more after the inverse to read the reconstructed samples in time order.

To reproduce this trace, use this `main()` in a study copy of the forward/inverse demonstrator. Inspect `x[2]` just before the first permutation and `x[1]` just after it.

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

## Run the supplied demo

The forward/inverse demo sets `N = 2*3*4*5`. The planner selects 5, 4, 3 and 2 in that order. Build with debug symbols and step from the first radix-5 stage to the next butterfly. The following PowerShell commands run the supplied `main` in its own output directory for `1.txt` and `2.txt`.

```powershell
g++ -std=c++17 -O0 -g -DNO_PAUSE universal_mixed_radix_fft_ifft_max_radix_97.cpp -o fft-demo.exe
New-Item -ItemType Directory -Force fft-demo-output | Out-Null
Push-Location fft-demo-output
try { ..\fft-demo.exe } finally { Pop-Location }
```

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

## Author and study materials

universal mixed radix fast fourier transform FFT c++ source code radix-2 radix-3 radix-4 radix-5 radix-7 radix-11 created 29.6.2017

Historical array declaration: `double (*tab)[10];`

author copyright marcin matysek (r)ewertyn.PL

[marcin.rewertyn@gmail.com](mailto:marcin.rewertyn@gmail.com)

open-source

[Earlier source versions](./archieve) · [Bug history](./BUGS.txt) · [Four inverse-transform methods in OpenOffice](./special/inverse%20fourier%20transform%20iDFT%20ifft%204%20methods%20in%20open%20office%20%20%20something%20extra.ods) · [MIT license](./LICENSE) · [Additional notices](./COPYING.txt).
