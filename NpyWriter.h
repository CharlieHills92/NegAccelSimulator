#ifndef NPYWRITER_H
#define NPYWRITER_H

/*! \file NpyWriter.h
 *  \brief Write a table of doubles as a NumPy .npy file, with named columns.
 *
 *  Chosen over HDF5 and over a bare dump because it costs nothing to add. The format is a
 *  short ASCII header followed by the raw little-endian payload, so this is ~60 lines with
 *  no library behind it, while HDF5 would put a hard build dependency into a Makefile that
 *  today needs only GSL, GTK and cairo. The read side is `numpy.load(path)`, and because
 *  the column names travel inside the file as a structured dtype, the caller gets
 *  `a["x"]`, `a["I"]` rather than having to remember a column order.
 *
 *  .npz was the other candidate. It is a zip container around exactly these bytes, and it
 *  earns its CRC32 and central-directory code only when there are several arrays to bundle.
 *  There is one table here.
 *
 *  Values are written as float64 exactly as held in memory, so a round trip through this
 *  file changes nothing -- which is the whole point next to the text writer, where
 *  formatting is lossy by construction.
 *
 *  Spec: numpy/doc/source/reference/generated/numpy.lib.format.html, version 1.0.
 */

#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace npy {

/*! \brief True if this build stores doubles and integers little-endian.
 *
 *  The header below declares '<f8'. Every machine this runs on is x86-64 or aarch64, both
 *  little-endian, but declaring a byte order and then writing another silently produces a
 *  file that numpy reads as garbage, so the caller is given the chance to refuse.
 */
inline bool host_is_little_endian() {
    const uint16_t probe = 0x0001;
    unsigned char bytes[sizeof(probe)];
    std::memcpy(bytes, &probe, sizeof(probe));
    return bytes[0] == 0x01;
}

/*! \brief Write \a rows records of \a columns.size() doubles as a structured .npy array.
 *
 *  \a data is row-major and must hold rows * columns.size() values: element (r,c) at
 *  data[r*columns.size() + c]. Reads back as a 1-D structured array of \a rows records.
 *
 *  Returns false if the file cannot be opened or the host is not little-endian; the caller
 *  decides whether that is fatal. Does not throw.
 */
inline bool write_table(const std::string& path,
                        const std::vector<std::string>& columns,
                        const std::vector<double>& data,
                        size_t rows) {
    if (!host_is_little_endian()) {
        return false;
    }
    const size_t ncol = columns.size();
    if (ncol == 0 || data.size() != rows * ncol) {
        return false;
    }

    // descr is a list of (name, type) pairs, which is what makes the columns addressable
    // by name on the numpy side.
    std::ostringstream descr;
    descr << "{'descr': [";
    for (size_t c = 0; c < ncol; ++c) {
        descr << "('" << columns[c] << "', '<f8')";
        if (c + 1 < ncol) {
            descr << ", ";
        }
    }
    descr << "], 'fortran_order': False, 'shape': (" << rows << ",), }";
    std::string header = descr.str();

    // The format requires the total of magic+version+length+header to be a multiple of 64,
    // and the header to end in a newline. Pad with spaces before that newline.
    const size_t prefix = 6 + 2 + 2;   // magic, version, uint16 header length
    size_t padded = prefix + header.size() + 1;
    const size_t remainder = padded % 64;
    if (remainder != 0) {
        header.append(64 - remainder, ' ');
    }
    header.push_back('\n');

    std::ofstream out(path.c_str(), std::ios::binary);
    if (!out.is_open()) {
        return false;
    }

    out.write("\x93NUMPY", 6);
    const unsigned char version[2] = { 0x01, 0x00 };
    out.write(reinterpret_cast<const char*>(version), 2);
    const uint16_t header_len = static_cast<uint16_t>(header.size());
    unsigned char len_le[2];
    len_le[0] = static_cast<unsigned char>(header_len & 0xFF);
    len_le[1] = static_cast<unsigned char>((header_len >> 8) & 0xFF);
    out.write(reinterpret_cast<const char*>(len_le), 2);
    out.write(header.data(), static_cast<std::streamsize>(header.size()));

    if (!data.empty()) {
        out.write(reinterpret_cast<const char*>(&data[0]),
                  static_cast<std::streamsize>(data.size() * sizeof(double)));
    }

    out.close();
    return out.good() || !out.fail();
}

} // namespace npy

#endif // NPYWRITER_H
