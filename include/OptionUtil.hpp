#ifndef OPTIONUTIL_HPP_
#define OPTIONUTIL_HPP_

#include <cmath>
#include <limits>
#include <sstream>
#include <string>
#include <type_traits>

/**
 * The most threads -t takes. The count goes to OpenMP as an int and every thread
 * of a team is started, so a number no machine has is a typing error or a wrapped
 * negative: -t -1 was read as 4294967295, with which uniqsketch and comparesketch
 * ran to the end and querysketch asked for a team of that size and ended in
 * libgomp's "Out of memory allocating 927712937064 bytes"; -t 100000 ended the
 * three tools in a segmentation fault under an address-space limit of 6 GB. 8 192
 * is the most logical CPUs an x86-64 Linux kernel is built for (NR_CPUS), so no
 * machine's core count is refused. A count within it that the machine cannot
 * start is not told here: under that limit comparesketch -t 2048 ends in libgomp's
 * "Thread creation failed" and -t 512 in std::bad_alloc, a 10 MB filter a thread.
 */
static constexpr unsigned MAX_THREADS = 8192;

/**
 * The most hash functions a Bloom filter option takes (uniqsketch -d and -s,
 * comparesketch -d). The count is the size of arrays on the stack (the hash values
 * of a k-mer in isTwoSafe, in the group scan and in the filters, 8 bytes each), so
 * an unbounded one overruns it: -d 2000000 and -d -1, read as 4294967295, ended
 * uniqsketch in a segmentation fault (comparesketch -d -1 in std::bad_alloc). At
 * 512 the arrays take 4 KB, and the blocked filter has no use for more: a k-mer's
 * bits lie in one block of 512.
 */
static constexpr unsigned MAX_HASHES = 512;

/**
 * Read the value of a numeric option from its argument, as the option loops of the
 * three tools do: `arg` holds the argument, `value` gets the number when it can be
 * used and is left as it was otherwise. Returns an empty string, or what is wrong
 * with the argument, for the message that names the option and the argument
 * ("is not an integer", "is negative", "is too large (at most 8192)").
 *
 * The loops used to extract with `arg >> value` and refuse the argument only when
 * characters were left over. That took, with exit status 0 or a crash later on:
 *   - a negative number for an unsigned option, which the extraction wraps (-1 is
 *     4294967295 in an unsigned field) without setting the stream's fail bit;
 *   - a number beyond the field's type, for which the extraction stores the type's
 *     limit and sets the fail bit, having read to the end of the argument
 *     (-c 4294967296 built with c = 2147483647);
 *   - an empty argument (-k ''), on which nothing is extracted and the end is
 *     reached at once: the option was dropped without a word;
 *   - with a standard library whose extraction reads them (libc++), nan and inf.
 * The number is still extracted from the stream, so what was taken before for a
 * number in range is taken now, a leading '+' and leading white space included. A
 * number a double cannot hold (1e999) counts as none.
 *
 * @param lowest   Smallest value the option takes. For a signed field 0 refuses a
 *                 negative number; without it the field's own limit applies.
 * @param highest  Largest value the option takes.
 */
template <typename T>
inline std::string optionValue(std::istringstream& arg, T& value,
                               T lowest = std::numeric_limits<T>::lowest(),
                               T highest = std::numeric_limits<T>::max()) {
    static_assert(std::is_arithmetic<T>::value && !std::is_same<T, bool>::value, "optionValue reads a number");
    const std::string text = arg.str();
    T read = T();
    arg >> read;
    auto bound = [](T limit) {
        std::ostringstream os;
        os << limit;
        return os.str();
    };
    if constexpr (std::is_floating_point<T>::value) {
        if (arg.fail() || !arg.eof() || !std::isfinite(read)) return "is not a number";
    } else {
        // An optional sign and digits, and nothing else, is an integer, whether or not
        // the field can hold it: the extraction fails on one it cannot hold.
        const size_t first = text.find_first_not_of(" \t\n\v\f\r");     // the extraction passes over leading white space
        const bool minus = first != std::string::npos && text[first] == '-';
        const size_t digits = first == std::string::npos ? first : first + (minus || text[first] == '+');
        if (digits == std::string::npos || digits >= text.size() ||
            text.find_first_not_of("0123456789", digits) != std::string::npos)
            return "is not an integer";
        bool takesNegative = false;                                       // an unsigned field takes none
        if constexpr (std::is_signed<T>::value) takesNegative = lowest < T();
        if (minus && !takesNegative && (arg.fail() || read != T())) return "is negative";
        if (arg.fail())
            return minus ? "is too small (at least " + bound(lowest) + ")" : "is too large (at most " + bound(highest) + ")";
    }
    if (read < lowest) return lowest == T() ? std::string("is negative") : "is too small (at least " + bound(lowest) + ")";
    if (read > highest) return "is too large (at most " + bound(highest) + ")";
    value = read;
    return std::string();
}

#endif // OPTIONUTIL_HPP_
