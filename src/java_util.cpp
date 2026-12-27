// Functions that need to behave exactly as they do in Java. See maxent.h

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "maxent.h"

namespace maxent {

JavaRandom::JavaRandom(long long seed) {
	state = ((unsigned long long)seed ^ 0x5DEECE66DULL) & ((1ULL << 48) - 1);
}

int JavaRandom::next(int bits) {
	state = (state * 0x5DEECE66DULL + 0xBULL) & ((1ULL << 48) - 1);
	// the bits as a signed 32 bit integer
	long long r = (long long)(state >> (48 - bits));
	if (r >= 2147483648LL) r -= 4294967296LL;
	return (int)r;
}

double JavaRandom::nextDouble() {
	long long a = (long long)next(26) << 27;
	return (double)(a + next(27)) / (double)(1LL << 53);
}

int JavaRandom::nextInt(int n) {
	int r = next(31);
	int m = n - 1;
	if ((n & m) == 0) { // a power of 2
		return (int)(((long long)n * (long long)r) >> 31);
	}
	long long u = r;
	// Java relies on integer overflow here
	while ((u - (u % n) + m) > 2147483647LL) {
		u = next(31);
	}
	return (int)(u % n);
}


static size_t med3(const std::vector<int> &x, size_t a, size_t b, size_t c, const dvec &v) {
	return (v[x[a]] < v[x[b]] ?
		(v[x[b]] < v[x[c]] ? b : v[x[a]] < v[x[c]] ? c : a) :
		(v[x[b]] > v[x[c]] ? b : v[x[a]] > v[x[c]] ? c : a));
}

static void vecswap(std::vector<int> &x, long a, long b, long n) {
	for (long i=0; i<n; i++) std::swap(x[a+i], x[b+i]);
}

// Bentley & McIlroy (1993), as in density.DoubleIndexSort
static void sort1(std::vector<int> &x, long off, long len, const dvec &v) {
	if (len < 7) {
		for (long i=off; i<len+off; i++) {
			for (long j=i; j>off && v[x[j-1]] > v[x[j]]; j--) {
				std::swap(x[j], x[j-1]);
			}
		}
		return;
	}
	long m = off + len/2;
	if (len > 7) {
		long l = off;
		long n = off + len - 1;
		if (len > 40) {
			long s = len/8;
			l = med3(x, l, l+s, l+2*s, v);
			m = med3(x, m-s, m, m+s, v);
			n = med3(x, n-2*s, n-s, n, v);
		}
		m = med3(x, l, m, n, v);
	}
	double p = v[x[m]];
	long a = off, b = a, c = off + len - 1, d = c;
	while (true) {
		while (b <= c && v[x[b]] <= p) {
			if (v[x[b]] == p) std::swap(x[a++], x[b]);
			b++;
		}
		while (c >= b && v[x[c]] >= p) {
			if (v[x[c]] == p) std::swap(x[c], x[d--]);
			c--;
		}
		if (b > c) break;
		std::swap(x[b++], x[c--]);
	}
	long n = off + len;
	long s = std::min(a-off, b-a);
	vecswap(x, off, b-s, s);
	s = std::min(d-c, n-d-1);
	vecswap(x, b, n-s, s);
	if ((s = b-a) > 1) sort1(x, off, s, v);
	if ((s = d-c) > 1) sort1(x, n-s, s, v);
}

std::vector<int> index_sort(const dvec &v) {
	std::vector<int> x(v.size());
	for (size_t i=0; i<x.size(); i++) x[i] = (int)i;
	sort1(x, 0, (long)x.size(), v);
	return x;
}


// The shortest number that is read back as the same value. "s" has the digits
// and "e" is the exponent of the scientific notation
static std::string java_number(const char *buf, bool negative) {
	std::string b(buf), digits;
	size_t epos = b.find('e');
	int e = std::atoi(b.c_str() + epos + 1);
	for (size_t i=0; i<epos; i++) {
		if (b[i] >= '0' && b[i] <= '9') digits += b[i];
	}
	while (digits.size() > 1 && digits.back() == '0') digits.pop_back();
	std::string out;
	if (e >= -3 && e < 7) {
		if (e < 0) {
			out = "0." + std::string(-e-1, '0') + digits;
		} else {
			while ((int)digits.size() < e+2) digits += '0';
			out = digits.substr(0, e+1) + "." + digits.substr(e+1);
		}
	} else {
		out = digits.substr(0, 1) + "." + (digits.size() > 1 ? digits.substr(1) : "0") + "E" + std::to_string(e);
	}
	return negative ? "-" + out : out;
}

static std::string special_number(double x) {
	if (std::isnan(x)) return "NaN";
	if (std::isinf(x)) return x > 0 ? "Infinity" : "-Infinity";
	return std::signbit(x) ? "-0.0" : "0.0";
}

std::string to_string_java(double x) {
	if (std::isnan(x) || std::isinf(x) || x == 0) return special_number(x);
	char buf[40];
	for (int p=0; p<17; p++) {
		std::snprintf(buf, sizeof(buf), "%.*e", p, std::fabs(x));
		if (std::strtod(buf, NULL) == std::fabs(x)) break;
	}
	return java_number(buf, x < 0);
}

std::string to_string_java(float x) {
	if (std::isnan(x) || std::isinf(x) || x == 0) return special_number(x);
	char buf[40];
	for (int p=0; p<9; p++) {
		std::snprintf(buf, sizeof(buf), "%.*e", p, (double)std::fabs(x));
		if (std::strtof(buf, NULL) == std::fabs(x)) break;
	}
	return java_number(buf, x < 0);
}

std::string format_fixed(double x, int decimals) {
	if (std::isnan(x)) return "NaN";
	if (std::isinf(x)) return x > 0 ? "Inf" : "-Inf";
	std::vector<char> buf(400);
	std::snprintf(buf.data(), buf.size(), "%.*f", decimals, x);
	return std::string(buf.data());
}

std::string format_decimals(double x, int decimals) {
	std::string s = format_fixed(x, decimals);
	if (s.find('.') != std::string::npos) {
		while (s.back() == '0') s.pop_back();
		if (s.back() == '.') s.pop_back();
	}
	return s;
}

std::string format_scientific(double x, int digits) {
	if (std::isnan(x) || std::isinf(x)) return format_fixed(x, 0);
	char buf[60];
	std::snprintf(buf, sizeof(buf), "%.*e", digits, x);
	std::string s(buf);
	size_t epos = s.find('e');
	int e = std::atoi(s.c_str() + epos + 1);
	s = s.substr(0, epos);
	if (s.find('.') != std::string::npos) {
		while (s.back() == '0') s.pop_back();
		if (s.back() == '.') s.pop_back();
	}
	return s + "E" + std::to_string(e);
}

}
