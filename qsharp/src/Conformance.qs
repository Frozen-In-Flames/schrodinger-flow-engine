// Conformance.qs -- Q# specification of the unitary steps of the
// Schrodinger-flow solver, with deterministic conformance test
// operations. This file is the specification: the C++ engine's kinetic
// step must implement the same operations, and the Python host
// (qsharp/host/conformance.py) checks all three implementations (Q#,
// C++ twin, brute-force Python) against each other on shared vectors.
//
// CONVENTIONS (documented because qubit ordering is the classic trap):
//   * A register qs : Qubit[] is BIG-ENDIAN: qs[0] is the most
//     significant qubit. The basis index of a register state is
//       j = sum_q bit(qs[q]) * 2^(n-1-q),   n = Length(qs).
//   * QuantumFourierTransform implements the positive-exponent DFT
//       |j> -> (1/sqrt(N)) * sum_k exp(+2*pi*i*j*k/N) |k>,
//     including the final qubit-reversal swaps. Its closed product form
//     under this convention is
//       QFT|j> = tensor_q ( |0> + exp(2*pi*i*j / 2^(q+1)) |1> ) / sqrt(2),
//     which is exactly what CheckQFTProductForm verifies, for every j.
//   * ApplyKineticPhase applies the diagonal unitary of one axis of the
//     solver's kinetic step: exp(-i * alpha * k(j)^2), where k(j) is the
//     centered wavenumber of the basis index,
//       k(j) = j        if j <= N/2
//            = j - N    if j >  N/2,
//     identical to the C++ solver's kwave() (at j = N/2, k = +N/2; the
//     sign is immaterial since only k^2 enters). alpha collects the
//     physical constants of one step: alpha = (hbar/m) * dt / 2 *
//     (2*pi/L)^2. The full 3D kinetic step is the tensor product of this
//     operation over the three axis registers.

namespace SchrodingerFlow.Conformance {

    // The quantum Fourier transform under the conventions above.
    operation QuantumFourierTransform(qs : Qubit[]) : Unit {
        let n = Length(qs);
        for q in 0..n - 1 {
            H(qs[q]);
            for r in q + 1..n - 1 {
                // angle = 2*pi / 2^(r-q+1)
                mutable denom = 4.0;
                for _ in 1..r - q - 1 {
                    set denom *= 2.0;
                }
                Controlled R1([qs[r]], (2.0 * 3.141592653589793 / denom, qs[q]));
            }
        }
        for q in 0..n / 2 - 1 {
            SWAP(qs[q], qs[n - 1 - q]);
        }
    }

    // Diagonal kinetic phase exp(-i * alpha * k(j)^2), decomposed exactly
    // into single-qubit R1 and pairwise controlled-R1 gates: with bits
    // b_p of j (p = bit weight exponent), k = sum_p c_p b_p with
    // c_p = +2^p for p < n-1 and c_{n-1} = -2^(n-1), so k^2 is a quadratic
    // pseudo-boolean function of the bits.
    operation ApplyKineticPhase(qs : Qubit[], alpha : Double) : Unit is Adj + Ctl {
        let n = Length(qs);
        // Qubit holding bit weight 2^p is qs[n-1-p].
        for p in 0..n - 1 {
            let cp = Coeff(p, n);
            R1(-alpha * cp * cp, qs[n - 1 - p]);
            for q in p + 1..n - 1 {
                let cq = Coeff(q, n);
                Controlled R1([qs[n - 1 - p]], (-2.0 * alpha * cp * cq, qs[n - 1 - q]));
            }
        }
    }

    // Small non-negative integer to Double, without library calls.
    function IntToDouble(v : Int) : Double {
        mutable d = 0.0;
        for _ in 1..v {
            set d += 1.0;
        }
        return d;
    }

    // Signed wavenumber coefficient c_p of bit weight 2^p.
    function Coeff(p : Int, n : Int) : Double {
        mutable c = 1.0;
        for _ in 1..p {
            set c *= 2.0;
        }
        if p == n - 1 {
            set c = -c;
        }
        return c;
    }

    // Prepare the basis state |j> (big-endian) on a fresh register.
    operation PrepareBasis(qs : Qubit[], j : Int) : Unit {
        let n = Length(qs);
        for q in 0..n - 1 {
            let bit = (j >>> (n - 1 - q)) &&& 1;
            if bit == 1 {
                X(qs[q]);
            }
        }
    }

    // Conformance check (a): QFT convention. Prepares |j>, applies the
    // QFT, then applies the inverse of the documented closed product
    // form. Returns true iff every qubit measures Zero, which happens
    // deterministically iff the QFT output equals the product form.
    operation CheckQFTProductForm(j : Int, n : Int) : Bool {
        use qs = Qubit[n];
        PrepareBasis(qs, j);
        QuantumFourierTransform(qs);
        for q in 0..n - 1 {
            // phi_q = 2*pi*j / 2^(q+1)
            mutable denom = 1.0;
            for _ in 1..q + 1 {
                set denom *= 2.0;
            }
            let phi = 2.0 * 3.141592653589793 * IntToDouble(j) / denom;
            R1(-phi, qs[q]);
            H(qs[q]);
        }
        mutable ok = true;
        for q in 0..n - 1 {
            if M(qs[q]) != Zero {
                set ok = false;
            }
            Reset(qs[q]);
        }
        return ok;
    }

    // Conformance check (b): kinetic phase, Ramsey style. An ancilla in
    // |+> controls ApplyKineticPhase on data prepared in |j>; the data
    // branch acquires the eigenphase theta_j = -alpha * k(j)^2. Undoing
    // the expected phase on the ancilla and measuring in the X basis
    // returns Zero deterministically iff the applied phase equals
    // expectedTheta (mod 2*pi). Passing expectedTheta + pi is the
    // negative control and must return false deterministically.
    operation RamseyCheckKinetic(j : Int, n : Int, alpha : Double,
                                 expectedTheta : Double) : Bool {
        use anc = Qubit();
        use qs = Qubit[n];
        PrepareBasis(qs, j);
        H(anc);
        Controlled ApplyKineticPhase([anc], (qs, alpha));
        R1(-expectedTheta, anc);
        H(anc);
        let m = M(anc);
        Reset(anc);
        for q in 0..n - 1 {
            Reset(qs[q]);
        }
        return m == Zero;
    }

    // For the state-dump comparison (c): prepare the uniform
    // superposition on n qubits and apply the kinetic phase. The host
    // calls DumpMachine around this where the API allows.
    operation PrepareUniformPhaseState(qs : Qubit[], alpha : Double) : Unit {
        for q in 0..Length(qs) - 1 {
            H(qs[q]);
        }
        ApplyKineticPhase(qs, alpha);
    }

    operation DumpUniformPhase(n : Int, alpha : Double) : Unit {
        use qs = Qubit[n];
        PrepareUniformPhaseState(qs, alpha);
        Std.Diagnostics.DumpMachine();
        for q in 0..n - 1 {
            Reset(qs[q]);
        }
    }
}
