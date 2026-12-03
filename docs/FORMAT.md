# Analyst .wiff format notes (reverse-engineered, Analyst 1.6.2)

All CFB streams have a 32-byte header. Offsets below are from the start of the stream.

## .wiff (OLE2 compound file)

| Stream | Content |
| --- | --- |
| `SampleSubtree/SampleTable` | uint16 n_methods at 40, uint16 n_samples at 42. Records of 30 bytes from 48: uint16 sample index (+0), uint32 acquisition time (+14, instrument wall-clock time stored as Unix seconds, read it as UTC), uint16 method index (+22). This is the sample -> method mapping. |
| `SampleSubtree/SampleIdxTable` | 16-byte records from 32: uint32 sample index, uint32 offset of the sample block in `.wiff.scan` (points at the marker). |
| `SampleSubtree/Sample{n}/SampleDABE/DATA` | From 36: uint16-length-prefixed UTF-16LE strings: name, sample ID, comment, data file, method file (.dam), rack code, autosampler, plate code, vial position. Then float32 injection volume (uL). The batch file `.dab` (`SAMPLE{n}/DATA`) has the same layout. |
| `SampleSubtree/Sample{n}/Idx` | One 54-byte entry per (cycle, experiment): uint32 byte offset in the block, uint32 byte count, float64 time (ms), float64 TIC, padding. Gives exact retention times. An interrupted run can end part way through a cycle. |
| `SampleSubtree/Sample{n}/Rsrc` | uint32 at 40 = number of Idx entries (cycles x experiments). |
| `SampleSubtree/Sample{n}/Log` | UTF-16 text: instrument, serial number, source temperature, vacuum and pump status, LC method. |
| `MethodSubtree/Method{k}/AcqMethodFileInfoStm` | Path of the .dam file and dates. |
| `MethodSubtree/Method{k}/DeviceMethod0/Period0/PeriodStream` | float64 at 36 = cycle time (ms). |
| `MethodSubtree/Method{k}/DeviceMethod0/Period0/Experiment{e}/MassRangeEx/MassRangeEx` | For each transition: uint16 byte length + UTF-16 name. Relative to the first byte of the name: Q1 float32 at -22, Q3 at -14, dwell (ms) at -10. After the name: blocks of uint16 length + tag (DP, EP, CE, CXP) + float32 start + float32 stop + uint32 padding. |
| `FileRec_Str` | Analyst version and original path. |

Tuning and infusion methods (Q1 scans, parameter ramps) have no MRM transitions. The decoder lists them as skipped.

## .wiff.scan

- 20-byte file header: uint32 1410, 0, 0, 0, 0.
- Each injection: marker 0x11111111, 20-byte header (uint32 1410, uint32 sample index, 0, 0, 0), then float32 intensities (cps) up to the next marker or the end of the file.
- Intensities are interleaved per cycle in transition order: experiment 0 transitions, then experiment 1, and so on.
