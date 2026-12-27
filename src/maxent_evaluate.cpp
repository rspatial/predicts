// Evaluation of MaxEnt models: AUC, permutation importance, thresholds, and splitting the data.
// See maxent.h  (FeaturedSpace.java, PermutationImportance.java, Runner.java, SampleSet.java)

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include "maxent.h"

namespace maxent {

// The standard deviation is as in DeLong et al. 1988, equation 2
AUC getAUC(dvec d, dvec y, const Fix &fix) {
	AUC out;
	// presences with missing values
	d.erase(std::remove_if(d.begin(), d.end(), [](double x) { return std::isnan(x); }), d.end());
	if (d.empty() || y.empty()) return out;
	std::sort(d.begin(), d.end());
	std::sort(y.begin(), y.end());
	long long dn=d.size(), yn=y.size(), dc=0, yc=0;
	long long auc2=0, e104=0, e014=0, e114=0, aucmax2=0;
	double cum=0, aucmax=0;
	while (dc < dn || yc < yn) {
		double t = (dc < dn && (yc == yn || d[dc] < y[yc])) ? d[dc] : y[yc];
		long long de=0, ye=0;
		for ( ; dc < dn && d[dc] == t; dc++) de++;
		for ( ; yc < yn && y[yc] == t; yc++) ye++;
		long long g = dn - dc;
		long long l = yc - ye;
		auc2 += de * l * 2 + de * ye;
		// QUIRK 10: aucmax2 is an integer, such that this is truncated
		aucmax2 = (long long)((double)aucmax2 + t * ye * (l * 2 + ye));
		aucmax += t * ye * (l * 2 + ye);
		cum += t * ye;
		e114 += de * l * 4 + de * ye;
		e104 += de * (l * (l-1) * 2 + ye * (ye-1) / 2 + l * ye * 2);
		e014 += ye * (g * (g-1) * 2 + de * (de-1) / 2 + g * de * 2);
	}
	out.auc = auc2 / ((double)(dn * yn) * 2.0);
	out.max = (fix[10] ? aucmax : aucmax2) / (cum * yn * 2.0);
	if (dn == 1) {
		out.sd = -1;
	} else {
		double a2 = out.auc * out.auc;
		double e10 = e104 / (2.0 * dn * yn * (yn-1)) - a2;
		double e01 = e014 / (2.0 * dn * (dn-1) * yn) - a2;
		double e11 = e114 / (4.0 * dn * yn) - a2;
		out.sd = std::sqrt(((yn-1) * e10 + (dn-1) * e01 + e11) / (double)(dn * yn));
	}
	return out;
}


// QUIRK 11: a single permutation, always with the same random numbers
dvec permutationImportance(const Data &d, const std::vector<std::string> &lambdas, const PredictOptions &opt, std::function<void()> interrupt) {
	size_t nv = d.nvar();
	std::vector<size_t> pres;
	for (size_t i=0; i<d.npres(); i++) if (d.complete(i)) pres.push_back(i);
	size_t np = pres.size();
	size_t n = np + d.nback();
	Predictor model(lambdas, d.names);
	std::vector<dvec> x(n, dvec(nv));
	for (size_t j=0; j<nv; j++) {
		for (size_t i=0; i<n; i++) {
			x[i][j] = (i < np) ? d.presence[j][pres[i]] : d.background[j][i-np];
		}
	}
	auto auc = [&](int var, const std::vector<int> &perm) {
		dvec p, b;
		dvec row;
		for (size_t i=0; i<n; i++) {
			row = x[i];
			if (var >= 0) row[var] = x[perm[i]][var];
			(i < np ? p : b).push_back(model.predict(row, opt));
		}
		return getAUC(p, b, opt.fix).auc;
	};

	JavaRandom rng(11111);
	double original = auc(-1, {});
	dvec out(nv);
	double total = 0;
	for (size_t j=0; j<nv; j++) {
		interrupt();
		dvec r(n);
		for (double &v : r) v = rng.nextDouble();
		out[j] = std::max(0.0, original - auc((int)j, index_sort(r)));
		total += out[j];
	}
	for (double &v : out) v *= (total <= 0) ? 0 : 100.0 / total;
	return out;
}


// ---- thresholds ----

static double exactBinomial(int success, int n, double p) {
	double prob = 0;
	for (int i=success; i<=n; i++) {
		long long fac = 1;
		int ii = (i >= n/2) ? i : n-i;
		for (int j=ii+1; j<=n; j++) fac *= j;
		for (int j=1; j<=n-ii; j++) fac /= j;
		prob += fac * std::pow(p, i) * std::pow(1-p, n-i);
	}
	return prob;
}

// Marsaglia, https://www.jstatsoft.org/v11/i04
static double cPhi(double x, bool fix) {
	static const double R[] = {1.25331413731550025, .421369229288054473, .236652382913560671,
		.162377660896867462, .123131963257932296, .0990285964717319214,
		.0827662865013691773, .0710695805388521071, .0622586659950261958};
	int j = (int)(.5 * (std::fabs(x) + 1));
	// QUIRK 12: 0 is not correct for x < -17
	if (j >= 9) return (fix && x < 0) ? 1 : 0;
	double pwr=1, a=R[j], z=2*j, b=a*z-1, h=std::fabs(x)-z, s=a+h*b, t=a, q=h*h;
	for (int i=2; s!=t; i+=2) {
		a = (a + z*b) / i;
		b = (b + z*a) / (i+1);
		pwr *= q;
		t = s;
		s = t + pwr * (a + h*b);
	}
	s = s * std::exp(-.5*x*x - .91893853320467274178);
	return (x >= 0) ? s : 1 - s;
}

static double normalBinomial(int n, double p, double rate, bool fix) {
	double mean = n * p;
	double sd = std::sqrt(n * p * (1-p));
	if (sd == 0) return (n > 0 && p != rate) ? 0 : 1;
	return cPhi((n * rate - mean) / sd, fix);
}


// i is the number of values in raw that are smaller than x, or -1 if unknown
static double interpolateCum(double x, long i, const dvec &raw, const dvec &cum, bool ties) {
	long n = (long)raw.size();
	if (i == -1) i = std::upper_bound(raw.begin(), raw.end(), x) - raw.begin();
	// QUIRK 19: if x occurs more than once, only the first one is included
	if (i < n && raw[i] == x) {
		while (ties && i+1 < n && raw[i+1] == x) i++;
		return cum[i];
	}
	if (i == 0) return 0;
	if (i == n) return cum[n-1];
	return cum[i-1] + (x - raw[i-1]) / (raw[i] - raw[i-1]) * (cum[i] - cum[i-1]);
}

// interpolateCumulative in Project.java
static double interpolateTable(const dvec &raw, const dvec &cum, double t) {
	long n = (long)raw.size();
	long i = std::lower_bound(raw.begin(), raw.end(), t) - raw.begin();
	if (i < n && raw[i] == t) return cum[i];
	if (i == 0) return t / raw[0] * cum[0];
	if (i == n) return cum[n-1];
	double frac = (t - raw[i-1]) / (raw[i] - raw[i-1]);
	return cum[i-1] + frac * (cum[i] - cum[i-1]);
}


Evaluation evaluate(const Model &m, const Data &d, const Params &p) {

	Evaluation out;
	// QUIRK 16: whether a presence and a background record with the same data are considered
	// to have the same prediction depends on rounding errors. Not if they are computed in the same way
	if (p.fix[16]) {
		out.backgroundRaw = m.pointDensity();
		for (double &x : out.backgroundRaw) x /= m.densityNormalizer;
	} else {
		out.backgroundRaw = m.weights();
	}
	dvec weights = out.backgroundRaw;
	std::sort(weights.begin(), weights.end());
	size_t nw = weights.size();

	auto rescale = [&](dvec v) {
		for (double &x : v) {
			x /= m.densityNormalizer;
			if (!std::isfinite(x) || x > 1) x = 1;
		}
		return v;
	};
	out.presenceRaw = m.sampleDensity(false);
	for (double &x : out.presenceRaw) x /= m.densityNormalizer;
	dvec train;
	for (double x : m.sampleDensity(false)) if (!std::isnan(x)) train.push_back(x);
	if (train.empty()) throw std::runtime_error("there are no presence records without missing values");
	train = rescale(train);
	std::sort(train.begin(), train.end());
	dvec test;
	bool hastest = d.ntest() > 0;
	if (hastest) test = rescale(m.sampleDensity(true));
	out.testRaw = test;

	dvec all = weights;
	all.insert(all.end(), train.begin(), train.end());
	all.insert(all.end(), test.begin(), test.end());
	std::vector<int> idx = index_sort(all);

	double sum=0, tmp=0;
	for (double w : weights) sum += w;
	dvec cweights(nw);
	for (size_t i=0; i<nw; i++) {
		tmp += weights[i];
		cweights[i] = 100.0 * tmp / sum;
	}

	std::vector<Threshold> &th = out.thresholds;
	auto add = [&](const std::string &name) {
		th.push_back(Threshold());
		th.back().name = name;
	};
	const int fixed[] = {1, 5, 10};
	for (int f : fixed) {
		add("Fixed cumulative value " + std::to_string(f));
		th.back().cumulative = f;
	}
	add("Minimum training presence");
	th.back().threshold = train[0];
	add("10 percentile training presence");
	th.back().threshold = train[train.size()/10];
	add("Equal training sensitivity and specificity");
	add("Maximum training sensitivity plus specificity");
	if (hastest) {
		add("Equal test sensitivity and specificity");
		add("Maximum test sensitivity plus specificity");
	}
	add("Balance training omission, predicted area and threshold value");
	add("Equate entropy of thresholded and original distributions");
	size_t nt = th.size();

	// cumulative values for which a line is written. QUIRK 13: 0.75 was probably meant to be .075
	dvec levels = {.000000001, .0000000025, .00000001, .000000025, .0000001, .00000025, .000001, .0000025,
		.00001, .000025, .00005, .0001, .00025, .0005, .001, .0025, .005, .01, .025, .05, p.fix[13] ? .075 : 0.75, .1, .2, .3, .4, .5,
		.6, .7, .8, .9, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.75};
	for (int i=8; i<=400; i++) levels.push_back(i / 4.0);
	std::sort(levels.begin(), levels.end());
	size_t current = 0;

	out.omission.push_back(std::string("Raw value,Corresponding cumulative value,Corresponding ")
		+ (p.logistic ? "Logistic" : "Cloglog") + " value,Fractional area,Training omission,Test omission");
	out.curve.resize(4);
	dvec rawTable, cumTable;

	size_t count[3] = {0, 0, 0};
	double expent = std::exp(m.entropy);
	size_t n = all.size();
	auto source = [&](size_t i) {
		size_t j = (size_t)idx[i];
		return (j < nw) ? 0 : (j < nw + train.size()) ? 1 : 2;
	};

	for (size_t i=0; i<n; i++) {
		double w = all[idx[i]];
		double area = 1.0 - count[0] / (double)nw;
		double trainom = count[1] / (double)train.size();
		double testom = hastest ? count[2] / (double)test.size() : 0;
		double cumulative = interpolateCum(w, (long)count[0], weights, cweights, p.fix[19]);
		double prob = m.occurrenceProbability(w);

		auto record = [&](Threshold &t, double val, bool init) {
			if ((init && !t.started) || val < t.value) {
				t.value = val;
				t.threshold = w;
				t.area = area;
				t.trainomission = trainom;
				t.testomission = testom;
				t.cumulative = cumulative;
				t.probability = prob;
				t.started = true;
			}
		};
		for (size_t j=0; j<3; j++) record(th[j], (cumulative >= th[j].cumulative) ? 0 : 1, false);
		for (size_t j=3; j<5; j++) record(th[j], (w == th[j].threshold) ? 0 : 1, false);
		record(th[5], std::fabs(trainom - area), true);
		record(th[6], trainom + area, true);
		if (hastest) {
			record(th[7], std::fabs(testom - area), true);
			record(th[8], testom + area, true);
		}
		record(th[nt-2], 6 * trainom + cumulative / 25.0 + area * 1.6, true);
		record(th[nt-1], area < expent / nw ? 0 : 1, false);

		out.curve[0].push_back(cumulative);
		out.curve[1].push_back(area);
		out.curve[2].push_back(trainom);
		out.curve[3].push_back(testom);

		if (current < levels.size() && cumulative >= levels[current]) {
			std::string raw = format_scientific(w, 5);
			std::string cum = format_decimals(cumulative, 9);
			out.omission.push_back(raw + "," + cum + "," + format_decimals(prob, 9) + "," + format_decimals(area, 9)
				+ "," + format_decimals(trainom, 9) + "," + format_decimals(testom, 9));
			// the rounded values are used below
			rawTable.push_back(std::strtod(raw.c_str(), NULL));
			cumTable.push_back(std::strtod(cum.c_str(), NULL));
			while (current < levels.size() && cumulative > levels[current]) current++;
		}
		count[source(i)]++;
		while (i+1 < n && all[idx[i+1]] == all[idx[i]]) count[source(++i)]++;
	}

	int ntest = (int)test.size();
	for (size_t j=0; j<nt; j++) {
		if (j < 3) th[j].cumulative = fixed[j];
		if (hastest && th[j].threshold != -1) {
			double rate = 1 - th[j].testomission;
			th[j].binomial = (ntest > 25) ? normalBinomial(ntest, th[j].area, rate, p.fix[12]) :
				exactBinomial((int)std::floor(rate * ntest + 0.5), ntest, th[j].area);
		}
	}
	for (double x : out.presenceRaw) out.presenceCumulative.push_back(interpolateTable(rawTable, cumTable, x));
	for (double x : out.testRaw) out.testCumulative.push_back(interpolateTable(rawTable, cumTable, x));
	for (double x : out.backgroundRaw) out.backgroundCumulative.push_back(interpolateCum(x, -1, weights, cweights, p.fix[19]));
	return out;
}


// ---- splitting the data ----

std::vector<Split> crossValidation(int n, int k, long long seed) {
	JavaRandom rng(seed);
	dvec r(n);
	for (double &v : r) v = rng.nextDouble();
	std::vector<int> order = index_sort(r);
	k = std::min(n, k);
	std::vector<Split> out(k);
	for (int i=0; i<n; i++) {
		for (int j=0; j<k; j++) {
			(order[i] % k == j ? out[j].test : out[j].train).push_back(i);
		}
	}
	return out;
}


static void takeTest(Split &s, int percent, JavaRandom &rng) {
	int n = (int)((percent * (int)s.train.size()) / 100.0);
	for (int j=0; j<n; j++) {
		int i = (int)(rng.nextDouble() * s.train.size());
		s.test.push_back(s.train[i]);
		s.train.erase(s.train.begin() + i);
	}
}


Split randomTest(int n, int percent, long long seed) {
	JavaRandom rng(seed);
	Split s;
	for (int i=0; i<n; i++) s.train.push_back(i);
	takeTest(s, percent, rng);
	return s;
}


std::vector<Split> replicate(int n, int k, bool bootstrap, int percent, long long seed) {
	JavaRandom rng(seed);
	std::vector<Split> out(k);
	for (Split &s : out) {
		for (int i=0; i<n; i++) s.train.push_back(bootstrap ? rng.nextInt(n) : i);
	}
	if (percent > 0) {
		for (Split &s : out) takeTest(s, percent, rng);
	}
	return out;
}

}
