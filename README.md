# Channel Coding — MATLAB Project

A MATLAB-based project for studying and simulating error-control coding techniques over noisy communication channels.

The project focuses on the construction, encoding, decoding, visualization, and performance evaluation of different channel coding schemes.

## Implemented Coding Schemes

### 1. Hamming Codes
- Hamming code matrix construction.
- Systematic encoding.
- Syndrome-based error detection and correction.
- Demonstration of single-bit and multiple-bit errors.

### 2. Quasi-Cyclic LDPC (QC-LDPC)
- Construction of QC-LDPC parity-check matrices using circulant permutation matrices.
- Systematic generator matrix construction.
- Tanner graph visualization.
- Sum-Product Belief Propagation decoding.
- LLR evolution and decoder convergence visualization.

### 3. Spatially Coupled LDPC (SC-LDPC)
- Construction of spatially coupled parity-check matrices.
- Edge-spreading and spatial coupling.
- Systematic encoding.
- Tanner graph visualization.
- Iterative belief propagation decoding.
- LLR evolution and convergence visualization.

## Channel Model

The project uses a binary phase-shift keying (BPSK) modulation scheme over an additive white Gaussian noise (AWGN) channel.

The simulations use configurable \(E_b/N_0\) values and account for the code rate when determining the transmitted signal amplitude.

## Repository Structure

```text
channel-coding/
│
├── functions/       # Shared MATLAB functions
├── Hamming/         # Hamming code demonstrations
├── QC-LDPC/         # QC-LDPC demonstrations
├── SC-LDPC/         # SC-LDPC demonstrations
│
└── README.md
```

## Getting Started

1. Clone or download the repository.
2. Open the project directory in MATLAB.
3. Run the desired demonstration script from its corresponding coding-scheme folder.

The demonstration scripts configure the path to the shared functions directory.

## Planned Improvements

- Configurable LDPC construction parameters, including lifting factor and spatial coupling length.
- More comprehensive BER, BLER, and FER simulations across different SNR values.
- Comparison of different LDPC constructions and decoding algorithms.
- Improved simulation reliability using error-based stopping criteria.
- Additional visualization tools for parity-check matrices, Tanner graphs, and decoder convergence.
- Regular and irregular LDPC code constructions.
- Min-Sum, Normalized Min-Sum, and Offset Min-Sum decoding algorithms.

## Project Status

This project is under active development. The repository contains initial implementations and demonstrations; simulation validation, documentation, and additional coding schemes are ongoing.
