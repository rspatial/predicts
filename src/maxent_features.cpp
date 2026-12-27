// The features used by MaxEnt. See maxent.h

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include "maxent.h"

namespace maxent {

Data Data::subset(const std::vector<size_t> &vars) const {
	Data out;
	for (size_t v : vars) {
		out.names.push_back(names[v]);
		out.categorical.push_back(categorical[v]);
		out.background.push_back(background[v]);
		out.presence.push_back(presence[v]);
		if (!test.empty()) out.test.push_back(test[v]);
	}
	return out;
}


// Estimate how precisely the variable was recorded, from the significant digits.
// Values that are closer to each other than that do not get their own knot. QUIRK 5
static double precision(double f) {
	f = std::fabs(f);
	double firstSig = std::floor(std::log(f) / std::log(10.0));
	double currentPower = std::pow(10.0, firstSig);
	int lastTwoDigits = 0;
	for (int i=1; i<=6; i++) {
		double q = f / currentPower;
		// as a cast to int in Java
		int currentDigit = std::isnan(q) ? 0 : (q >= 2147483647.0 ? 2147483647 : (int)q);
		lastTwoDigits = (int)(((long long)lastTwoDigits * 10 + currentDigit) % 100);
		if (i >= 2) {
			if (lastTwoDigits == 0 || lastTwoDigits == 1 || lastTwoDigits == 99 || lastTwoDigits == 98) {
				return currentPower * 50.0;
			}
		}
		f = f - currentDigit * currentPower;
		currentPower = currentPower / 10.0;
	}
	return currentPower * 5.0;
}


// The middle and half-width of the confidence interval for the mean of a feature.
static void setInterval(double avg, double std, size_t n, double beta, double &mid, double &dev) {
	double low  = avg - beta / std::sqrt((double)n) * std;
	double high = avg + beta / std::sqrt((double)n) * std;
	mid = 0.5 * (low + high);
	dev = 0.5 * (high - low);
}


double Generator::eval(double d, size_t i) const {
	if (hinge) {
		return (d > thr[i]) ? (d - thr[i]) / (maxVal - thr[i]) : 0.0;
	}
	return (d > thr[i]) ? 1.0 : 0.0;
}


void Generator::initialize(double minDeviation, bool skipZero) {

	int np = (int)points.size();
	int ns = (int)samples.size();
	int nv = np + ns;

	sorted.resize(nv);
	for (int i=0; i<np; i++) sorted[i] = i;
	for (int i=0; i<ns; i++) sorted[np+i] = -i-1;
	std::stable_sort(sorted.begin(), sorted.end(), [this](int a, int b) { return value(a) < value(b); });

	double prec = std::numeric_limits<double>::infinity();
	for (int i : sorted) {
		// the precision of zero is zero
		if (skipZero && value(i) == 0) continue;
		prec = std::min(prec, precision(value(i)));
	}

	maxVal = value(sorted[nv-1]);
	double lastVal = value(sorted[0]);
	valToThr.assign(nv, -1);
	for (int i=0; i<nv; i++) {
		double val = value(sorted[i]);
		if (val - lastVal > prec) {
			valToThr[i] = (int)thr.size();
			thr.push_back((val + lastVal) / 2.0);
			lastVal = val;
		}
	}

	int nthr = (int)thr.size();
	exported.assign(nthr, nullptr);
	sampleExpectation.assign(nthr, 0);
	sampleDeviation.assign(nthr, 0);
	expectation.assign(nthr, 0);

	first = 0;
	last = nthr;
	if (!hinge) {
		// only use thresholds within the range of the presences
		double smin = *std::min_element(samples.begin(), samples.end());
		double smax = *std::max_element(samples.begin(), samples.end());
		int i;
		for (i=0; i<nthr; i++) if (smin <= thr[i]) break;
		first = i;
		for (i=nthr; i>0; i--) if (smax > thr[i-1]) break;
		last = i;
	}

	double sum1=0, sum2=0, n=ns, wsum=0;
	for (int i=nv-1; i>=0; i--) {
		if (sorted[i] < 0) {
			double val = hinge ? value(sorted[i]) : 1.0;
			sum1 += val;
			sum2 += val * val;
			wsum += 1;
		}
		int k = valToThr[i];
		if (k < first || k >= last) continue;
		double avg, std = 0.5;
		if (hinge) {
			double t = thr[k];
			double csum1 = (sum1 - t * wsum) / (maxVal - t);
			double csum2 = (sum2 - 2 * sum1 * t + t * t * wsum) / (maxVal - t) / (maxVal - t);
			avg = csum1 / n;
			if (ns > 1) {
				std = (csum2 < n * avg * avg) ? 0.0 : std::sqrt((csum2 - n * avg * avg) / (n - 1));
				std = std::min(std, 0.5);
				// QUIRK 7: there is a minimum for hinge features, but not for the other features
				std = std::max(std, 1 / std::sqrt(n));
			}
		} else {
			avg = sum1 / n;
			if (ns > 1) {
				std = (sum2 < n * avg * avg) ? 0.0 : std::sqrt((sum2 - n * avg * avg) / (n - 1));
				std = std::min(std, 0.5);
			}
		}
		setInterval(avg, std, ns, beta, sampleExpectation[k], sampleDeviation[k]);
		sampleDeviation[k] = std::max(sampleDeviation[k], minDeviation);
	}
}


void Generator::updateExpectations(const dvec &density, double densityNormalizer) {
	double sum=0, wsum=0;
	for (int i=(int)sorted.size()-1; i>=0; i--) {
		int j = sorted[i];
		if (j >= 0) {
			if (hinge) sum += points[j] * density[j];
			wsum += density[j];
		}
		int k = valToThr[i];
		if (k >= first && k < last) {
			if (hinge) {
				expectation[k] = (sum - thr[k] * wsum) / densityNormalizer / (maxVal - thr[k]);
			} else {
				expectation[k] = wsum / densityNormalizer;
			}
		}
	}
	for (int k=first; k<last; k++) {
		if (exported[k]) exported[k]->expectation = expectation[k];
	}
}


std::unique_ptr<Feature> Generator::make(size_t i) const {
	std::unique_ptr<Feature> f(new Feature);
	f->type = hinge ? HINGE : THRESHOLD;
	f->name = name;
	f->vars = {var};
	f->reverse = reverse;
	f->generated = true;
	f->min = thr[i];
	f->max = hinge ? maxVal : 1.0;
	f->beta = beta;
	f->points.reserve(points.size());
	for (double d : points) f->points.push_back(eval(d, i));
	for (double d : samples) f->samples.push_back(eval(d, i));
	for (double d : test) f->test.push_back(eval(d, i));
	f->sampleExpectation = sampleExpectation[i];
	f->sampleDeviation = sampleDeviation[i];
	f->expectation = expectation[i];
	return f;
}


// ---- the parts of Model that deal with making features ----

Model::Model(const Data &d, const Params &p, std::function<void()> interrupt) : data(d), par(p), interrupt(interrupt) {
	if (data.npres() == 0) throw std::runtime_error("there are no presence records");
	if (data.nback() == 0) throw std::runtime_error("there are no background records");
	minDeviation *= par.betamultiplier;
	addPresences();
	setBetas();
	makeFeatures();
	setSampleExpectations();
}


// Add presences to the background if their combination of values does not occur there
void Model::addPresences() {
	points = data.background;
	npoints = data.nback();
	if (!(par.addsamples || par.addallsamples)) return;

	// Records are compared with a hash
	JavaRandom rng(0);
	size_t nv = data.nvar();
	dvec rnd(nv);
	for (double &r : rnd) r = rng.nextDouble();
	dvec hash(npoints, 0);
	for (size_t j=0; j<nv; j++) {
		for (size_t i=0; i<npoints; i++) hash[i] += rnd[j] * points[j][i];
	}
	std::sort(hash.begin(), hash.end());
	for (size_t i=0; i<data.npres(); i++) {
		double r = 0;
		for (size_t j=0; j<nv; j++) r += rnd[j] * data.presence[j][i];
		if (par.addallsamples || !std::binary_search(hash.begin(), hash.end(), r)) {
			added.push_back(i);
			// QUIRK 8: presences are not compared with each other
			if (par.fix[8]) hash.insert(std::upper_bound(hash.begin(), hash.end(), r), r);
		}
	}
	for (size_t j=0; j<nv; j++) {
		for (size_t i : added) points[j].push_back(data.presence[j][i]);
	}
	npoints += added.size();
}


static double interpolate(const std::vector<int> &x, const dvec &y, int xx) {
	size_t i;
	for (i=0; i<x.size(); i++) if (xx <= x[i]) break;
	if (i == 0) return y[0];
	if (i == x.size()) return y[i-1];
	return y[i-1] + (y[i] - y[i-1]) * (xx - x[i-1]) / (x[i] - x[i-1]);
}


// the amount of regularization for each type of feature
void Model::setBetas() {
	int n = (int)data.npres();
	bool all = !par.autofeature;
	if (par.product && (all || n >= par.lq2lqpt)) {
		beta_lqp = interpolate({0, 10, 17, 30, 100}, {2.6, 1.6, 0.9, 0.55, 0.05}, n);
	} else if (par.quadratic && (all || n >= par.l2lq)) {
		beta_lqp = interpolate({0, 10, 17, 30, 100}, {1.3, 0.8, 0.5, 0.25, 0.05}, n);
	} else {
		beta_lqp = interpolate({10, 30, 100}, {1.0, 0.2, 0.05}, n);
	}
	beta_thr = interpolate({0, 100}, {2.0, 1.0}, n);
	beta_hge = 0.5;
	if (par.dosqrtcat) {
		beta_cat = std::sqrt(beta_lqp * interpolate({10, 17, 30}, {0.2, 0.1, 0.05}, n));
	} else {
		beta_cat = interpolate({0, 10, 17}, {0.65, 0.5, 0.25}, n);
	}
	if (par.beta_categorical >= 0) beta_cat = par.beta_categorical;
	if (par.beta_threshold >= 0) beta_thr = par.beta_threshold;
	if (par.beta_hinge >= 0) beta_hge = par.beta_hinge;
	if (par.beta_lqp >= 0) beta_lqp = par.beta_lqp;
}


static void clamp(dvec &v, double min, double max) {
	for (double &d : v) d = std::min(std::max(d, min), max);
}


void Model::makeFeature(FeatureType type, const std::vector<size_t> &vars, const std::string &name,
		const std::vector<dvec> &p, const std::vector<dvec> &s, const std::vector<dvec> &t) {

	std::unique_ptr<Feature> f(new Feature);
	f->type = type;
	f->vars = vars;
	f->name = name;
	size_t a = vars[0], b = vars.back();
	auto compute = [&](const std::vector<dvec> &from, dvec &to) {
		if (from.empty()) return;
		to = from[a];
		if (type != LINEAR) {
			for (size_t i=0; i<to.size(); i++) to[i] *= from[b][i];
		}
	};
	compute(p, f->points);
	compute(s, f->samples);
	compute(t, f->test);
	f->min = *std::min_element(f->points.begin(), f->points.end());
	f->max = *std::max_element(f->points.begin(), f->points.end());
	if (par.doclamp) {
		clamp(f->samples, f->min, f->max);
		clamp(f->test, f->min, f->max);
	}
	double scale = f->max - f->min;
	if (scale == 0) scale = 1;
	for (double &d : f->points) d = (d - f->min) / scale;
	for (double &d : f->samples) d = (d - f->min) / scale;
	for (double &d : f->test) d = (d - f->min) / scale;
	f->beta = beta_lqp * par.betamultiplier;
	auto it = par.featurebeta.find(name);
	if (it != par.featurebeta.end()) f->beta = it->second;
	features.push_back(std::move(f));
}


void Model::makeFeatures() {

	int n = (int)data.npres();
	bool all = !par.autofeature;
	bool square = par.quadratic && (all || n >= par.l2lq);
	bool product = par.product && (all || n >= par.lq2lqpt);
	bool threshold = par.threshold && (all || n >= par.lq2lqpt);
	bool hinge = par.hinge && (all || n >= par.hingethr);

	std::vector<size_t> cont;
	size_t nactive = 0;
	for (size_t v=0; v<data.nvar(); v++) {
		if (!data.categorical[v]) {
			cont.push_back(v);
			continue;
		}
		dvec cats = points[v];
		std::sort(cats.begin(), cats.end());
		cats.erase(std::unique(cats.begin(), cats.end()), cats.end());
		for (size_t i=0; i<cats.size(); i++) {
			float target = (float)cats[i];
			std::unique_ptr<Feature> f(new Feature);
			f->type = BINARY;
			f->vars = {v};
			f->name = "(" + data.names[v] + "=" + to_string_java(target) + ")";
			f->firstCategory = (i == 0);
			for (double d : points[v]) f->points.push_back(d == target);
			for (double d : data.presence[v]) f->samples.push_back(d == target);
			if (data.ntest() > 0) {
				for (double d : data.test[v]) f->test.push_back(d == target);
			}
			f->beta = beta_cat * par.betamultiplier;
			features.push_back(std::move(f));
			nactive++;
		}
	}

	std::vector<dvec> smp = data.presence, tst = data.test;
	std::vector<bool> constant(data.nvar(), false);
	for (size_t v : cont) {
		double mn = *std::min_element(points[v].begin(), points[v].end());
		double mx = *std::max_element(points[v].begin(), points[v].end());
		constant[v] = (mn == mx);
		if (par.doclamp) {
			clamp(smp[v], mn, mx);
			if (!tst.empty()) clamp(tst[v], mn, mx);
		}
	}

	// linear features are always made because they are needed for clamping
	for (size_t v : cont) {
		makeFeature(LINEAR, {v}, data.names[v], points, smp, tst);
		features.back()->active = par.linear;
		nactive += par.linear;
	}
	if (square) {
		for (size_t v : cont) makeFeature(SQUARE, {v}, data.names[v] + "^2", points, smp, tst);
		nactive += cont.size();
	}
	if (product) {
		for (size_t i=0; i<cont.size(); i++) {
			for (size_t j=i+1; j<cont.size(); j++) {
				if (constant[cont[i]] || constant[cont[j]]) continue;
				makeFeature(PRODUCT, {cont[i], cont[j]}, data.names[cont[i]] + "*" + data.names[cont[j]], points, smp, tst);
				nactive++;
			}
		}
	}

	auto addGenerator = [&](bool ishinge, size_t v, bool reverse) {
		std::unique_ptr<Generator> g(new Generator);
		g->hinge = ishinge;
		g->reverse = reverse;
		g->name = data.names[v];
		g->var = v;
		g->beta = (ishinge ? beta_hge : beta_thr) * par.betamultiplier;
		g->points = points[v];
		g->samples = smp[v];
		if (!tst.empty()) g->test = tst[v];
		if (reverse) {
			for (double &d : g->points) d = -d;
			for (double &d : g->samples) d = -d;
			for (double &d : g->test) d = -d;
		}
		g->initialize(minDeviation, par.fix[5]);
		generators.push_back(std::move(g));
		nactive++;
	};
	if (threshold) {
		for (size_t v : cont) addGenerator(false, v, false);
	}
	if (hinge) {
		for (size_t v : cont) {
			addGenerator(true, v, false);
			addGenerator(true, v, true);
		}
	}
	if (nactive == 0) throw no_features();
}


// the means of the features for the presences, and the regularization
void Model::setSampleExpectations() {
	double n = (double)data.npres();
	for (auto &f : features) {
		double mn = *std::min_element(f->points.begin(), f->points.end());
		double mx = *std::max_element(f->points.begin(), f->points.end());
		double avg=0, std=0;
		for (double d : f->samples) {
			avg += d;
			std += d * d;
		}
		double maxstd = 0.5 * (mx - mn);
		if (n == 1) {
			std = maxstd;
		} else {
			avg /= n;
			std = (std < n * avg * avg) ? 0.0 : std::sqrt((std - n * avg * avg) / (n - 1));
			std = std::min(std, maxstd);
		}
		setInterval(avg, std, data.npres(), f->beta, f->sampleExpectation, f->sampleDeviation);
		if (f->sampleDeviation < minDeviation) {
			if (f->type == BINARY && f->sampleExpectation == 1) {
				f->sampleDeviation = 1 / (2 * n);
			} else {
				f->sampleDeviation = minDeviation;
			}
		}
	}
}

}
