#!/usr/bin/env python3
"""Plot raw current signals and their summed Fourier spectrum."""

import argparse
from array import array
from pathlib import Path

import numpy as np
import ROOT


def plot_fourier_spectrum(tree: ROOT.TTree, output_path: Path) -> None:
    entries = int(tree.GetEntries())
    if entries == 0:
        raise ValueError("TTree 'raw_signals' contains no events")

    sample_period_ns = 1.0
    summed_amplitude = None
    sample_count = None
    for entry in range(entries):
        if tree.GetEntry(entry) <= 0:
            raise ValueError(f"Could not read entry {entry}")

        samples = np.asarray([float(sample) for sample in tree.raw_signal])
        if samples.size == 0:
            raise ValueError(f"Raw signal for entry {entry} is empty")
        if sample_count is not None and samples.size != sample_count:
            raise ValueError("Raw signals have inconsistent sample counts")
        sample_count = samples.size

        spectrum = np.abs(np.fft.rfft(samples)) / sample_count
        if sample_count % 2 == 0:
            spectrum[1:-1] *= 2
        else:
            spectrum[1:] *= 2

        if summed_amplitude is None:
            summed_amplitude = spectrum
        else:
            summed_amplitude += spectrum

    if sample_count is None or summed_amplitude is None:
        raise ValueError("TTree 'raw_signals' contains no valid events")

    frequencies_ghz = np.fft.rfftfreq(sample_count, d=sample_period_ns)
    positive_frequencies = frequencies_ghz[1:]
    positive_amplitudes = summed_amplitude[1:]
    if len(positive_frequencies) == 0:
        raise ValueError("At least two samples per event are required for the spectrum")

    graph = ROOT.TGraph(
        len(positive_frequencies),
        array("d", positive_frequencies),
        array("d", positive_amplitudes),
    )
    graph.SetTitle(
        f"Summed raw-current Fourier spectrum ({entries} events);"
        "Frequency [GHz];Summed amplitude [native units]"
    )
    graph.SetLineWidth(2)

    canvas = ROOT.TCanvas("raw_signal_fourier_canvas", "Fourier spectrum", 1000, 600)
    canvas.SetLogx()
    graph.Draw("AL")
    canvas.SaveAs(str(output_path))
    print(f"Events included: {entries}; frequency bins: {len(frequencies_ghz)}")
    print(f"Fourier spectrum saved to: {output_path}")


def reconstruct_frequency_band(
    samples: np.ndarray,
    minimum_frequency_ghz: float,
    maximum_frequency_ghz: float,
) -> np.ndarray:
    if samples.ndim != 1 or samples.size < 2:
        raise ValueError("Raw signals must contain at least two samples")
    if not np.all(np.isfinite(samples)):
        raise ValueError("Raw signals must contain only finite samples")

    frequencies_ghz = np.fft.rfftfreq(samples.size, d=1.0)
    spectrum = np.fft.rfft(samples)
    in_band = (frequencies_ghz >= minimum_frequency_ghz) & (
        frequencies_ghz <= maximum_frequency_ghz
    )
    if not np.any(in_band):
        raise ValueError(
            "The selected frequency interval contains no frequency bins "
            "for this waveform"
        )

    spectrum[~in_band] = 0
    return np.fft.irfft(spectrum, n=samples.size)


def save_reconstructed_signals(
    tree: ROOT.TTree,
    output_path: Path,
    minimum_frequency_ghz: float,
    maximum_frequency_ghz: float,
) -> None:
    entries = int(tree.GetEntries())
    if entries == 0:
        raise ValueError("TTree 'raw_signals' contains no events")

    output_file = ROOT.TFile.Open(str(output_path), "RECREATE")
    if not output_file or output_file.IsZombie():
        raise OSError(f"Cannot create ROOT file: {output_path}")

    processed_entries = min(entries, 10)
    try:
        output_file.SetCompressionLevel(4)
        output_file.cd()
        output_tree = ROOT.TTree(
            "reconstructed_signals",
            "First 10 raw signals and frequency-band reconstructions",
        )
        event = array("Q", [0])
        original_signal = ROOT.std.vector("float")()
        reconstructed_signal = ROOT.std.vector("float")()
        output_tree.Branch("event", event, "event/l")
        output_tree.Branch("original_raw_signal", original_signal)
        output_tree.Branch("reconstructed_raw_signal", reconstructed_signal)

        for entry in range(processed_entries):
            if tree.GetEntry(entry) <= 0:
                raise ValueError(f"Could not read entry {entry}")

            samples = np.asarray([float(sample) for sample in tree.raw_signal])
            reconstructed = reconstruct_frequency_band(
                samples, minimum_frequency_ghz, maximum_frequency_ghz
            )
            event_id = int(tree.event)
            event[0] = event_id
            original_signal.clear()
            reconstructed_signal.clear()
            for sample in samples:
                original_signal.push_back(float(sample))
            for sample in reconstructed:
                reconstructed_signal.push_back(float(sample))

            if output_tree.Fill() < 0:
                raise OSError(f"Could not write reconstructed entry {entry}")

            time_ns = array("d", range(samples.size))
            original_graph = ROOT.TGraph(
                samples.size,
                time_ns,
                array("d", (float(sample) for sample in samples)),
            )
            original_graph.SetLineColor(ROOT.kBlue + 1)
            original_graph.SetLineWidth(2)
            original_graph.SetTitle(
                f"Raw signal reconstruction - event {event_id};"
                "Time [ns];Current signal [native units]"
            )

            reconstructed_graph = ROOT.TGraph(
                reconstructed.size,
                time_ns,
                array("d", (float(sample) for sample in reconstructed)),
            )
            reconstructed_graph.SetLineColor(ROOT.kRed + 1)
            reconstructed_graph.SetLineWidth(2)

            canvas = ROOT.TCanvas(
                f"reconstruction_entry_{entry:02d}",
                f"Signal reconstruction - event {event_id}",
                1000,
                600,
            )
            original_graph.Draw("AL")
            reconstructed_graph.Draw("L SAME")
            legend = ROOT.TLegend(0.68, 0.78, 0.88, 0.88)
            legend.AddEntry(original_graph, "Original", "l")
            legend.AddEntry(reconstructed_graph, "Reconstructed", "l")
            legend.Draw()
            output_file.cd()
            if canvas.Write() <= 0:
                raise OSError(
                    f"Could not write canvas for entry {entry} to: {output_path}"
                )

        if output_tree.Write() <= 0:
            raise OSError(f"Could not write ROOT tree to: {output_path}")
    finally:
        output_file.Close()

    print(
        f"Waveforms saved: {processed_entries} / {entries}; "
        f"frequency interval: [{minimum_frequency_ghz}, "
        f"{maximum_frequency_ghz}] GHz"
    )
    print(f"Reconstructed signals saved to: {output_path}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root_file", type=Path, help="Input runXX_raw_signal.root")
    plot_mode = parser.add_mutually_exclusive_group()
    plot_mode.add_argument(
        "--event", type=int, help="Zero-based entry to plot (default: 0)"
    )
    plot_mode.add_argument(
        "--fourier",
        action="store_true",
        help="Sum the single-sided Fourier amplitude spectra of all events",
    )
    plot_mode.add_argument(
        "--reconstruct",
        action="store_true",
        help="Reconstruct the first 10 raw signals using a frequency interval",
    )
    parser.add_argument(
        "--frequency-range",
        type=float,
        nargs=2,
        metavar=("MIN_GHZ", "MAX_GHZ"),
        help="Inclusive frequency interval for --reconstruct",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="Output PDF or ROOT file (default: inferred from input file and mode)",
    )
    args = parser.parse_args()

    if args.event is not None and args.event < 0:
        parser.error("--event must be non-negative")
    if args.reconstruct and args.frequency_range is None:
        parser.error("--reconstruct requires --frequency-range MIN_GHZ MAX_GHZ")
    if not args.reconstruct and args.frequency_range is not None:
        parser.error("--frequency-range can only be used with --reconstruct")
    if args.frequency_range is not None:
        minimum_frequency_ghz, maximum_frequency_ghz = args.frequency_range
        if (
            not np.isfinite(minimum_frequency_ghz)
            or not np.isfinite(maximum_frequency_ghz)
            or minimum_frequency_ghz < 0
            or minimum_frequency_ghz > maximum_frequency_ghz
        ):
            parser.error(
                "Frequency bounds must be finite, non-negative, and ordered"
            )

    ROOT.gROOT.SetBatch(True)
    root_file = ROOT.TFile.Open(str(args.root_file), "READ")
    if not root_file or root_file.IsZombie():
        parser.error(f"Cannot open ROOT file: {args.root_file}")

    try:
        tree = root_file.Get("raw_signals")
        if not tree or not tree.InheritsFrom("TTree"):
            parser.error("TTree 'raw_signals' not found in input file")

        for branch_name in ("event", "raw_signal"):
            if not tree.GetBranch(branch_name):
                parser.error(
                    f"Branch '{branch_name}' not found in TTree 'raw_signals'"
                )

        if args.reconstruct:
            output_path = args.output or args.root_file.with_name(
                f"{args.root_file.stem}_reconstructed_"
                f"{minimum_frequency_ghz:g}-{maximum_frequency_ghz:g}GHz.root"
            )
            if output_path.resolve() == args.root_file.resolve():
                parser.error("Output ROOT file must differ from the input file")
            try:
                save_reconstructed_signals(
                    tree,
                    output_path,
                    minimum_frequency_ghz,
                    maximum_frequency_ghz,
                )
            except (OSError, ValueError) as error:
                parser.error(str(error))
            return 0

        if args.fourier:
            output_path = args.output or args.root_file.with_name(
                f"{args.root_file.stem}_fourier_spectrum.pdf"
            )
            try:
                plot_fourier_spectrum(tree, output_path)
            except ValueError as error:
                parser.error(str(error))
            return 0

        event_index = args.event if args.event is not None else 0
        entries = int(tree.GetEntries())
        if event_index >= entries:
            parser.error(
                f"Entry {event_index} is out of range; file contains {entries} events"
            )
        if tree.GetEntry(event_index) <= 0:
            parser.error(f"Could not read entry {event_index}")

        samples = tree.raw_signal
        sample_count = len(samples)
        if sample_count == 0:
            parser.error(f"Raw signal for entry {event_index} is empty")

        sample_period_ns = 1.0
        times = array("d", (index * sample_period_ns for index in range(sample_count)))
        values = array("d", (-float(sample) for sample in samples))
        graph = ROOT.TGraph(sample_count, times, values)
        graph.SetTitle(
            f"Raw current signal - event {int(tree.event)};"
            "Time [ns];Current signal [native units]"
        )
        graph.SetLineWidth(2)

        canvas = ROOT.TCanvas("raw_signal_canvas", "Raw current signal", 1000, 600)
        graph.Draw("AL")
        output_path = args.output or args.root_file.with_name(
            f"{args.root_file.stem}_event_{int(tree.event):04d}.pdf"
        )
        canvas.SaveAs(str(output_path))

        print(
            f"Entry: {event_index}; event id: {int(tree.event)}; samples: {sample_count}"
        )
        print(f"Minimum: {min(values):g}; maximum: {max(values):g}")
        print(f"Plot saved to: {output_path}")
        return 0
    finally:
        root_file.Close()


if __name__ == "__main__":
    raise SystemExit(main())
