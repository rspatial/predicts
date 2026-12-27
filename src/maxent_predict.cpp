// Predict with a MaxEnt model, from the contents of a "lambdas" file. See maxent.h
// (Project.java)

#include <cmath>
#include <cstdlib>
#include <sstream>
#include <stdexcept>
#include "maxent.h"

namespace maxent {

Predictor::Predictor(const std::vector<std::string> &lambdas, const std::vector<std::string> &names) {

	rangeIndex.assign(names.size(), -1);

	auto find = [&](const std::string &s) {
		for (size_t i=0; i<names.size(); i++) if (names[i] == s) return i;
		throw std::runtime_error("variable '" + s + "' is missing");
	};
	auto number = [](const std::string &s) {
		return std::strtod(s.c_str(), NULL);
	};

	for (const std::string &line : lambdas) {
		if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
		std::vector<std::string> v;
		std::stringstream ss(line);
		std::string s;
		while (std::getline(ss, s, ',')) v.push_back(s);
		if (v.size() < 2) throw std::runtime_error("cannot understand this model: " + line);
		std::string d = v[0];
		Term t;
		t.lambda = number(v[1]);
		t.min = v.size() > 3 ? number(v[2]) : 0;
		t.max = v.size() > 3 ? number(v[3]) : 1;
		t.v1 = t.v2 = 0;
		t.value = 0;
		t.reverse = t.clamp1 = t.clamp2 = false;
		size_t i;
		if ((i = d.find('*')) != std::string::npos) {
			t.type = PRODUCT;
			t.v1 = find(d.substr(0, i));
			t.v2 = find(d.substr(i+1));
			t.clamp1 = rangeIndex[t.v1] >= 0;
			t.clamp2 = rangeIndex[t.v2] >= 0;
		} else if ((i = d.find("^2")) != std::string::npos) {
			t.type = SQUARE;
			t.v1 = find(d.substr(0, i));
			t.clamp1 = rangeIndex[t.v1] >= 0;
		} else if ((i = d.find("^p")) != std::string::npos) {
			t.type = POLYHEDRAL;
			t.v1 = find(d.substr(0, i));
			t.clamp1 = rangeIndex[t.v1] >= 0;
		} else if ((i = d.find('=')) != std::string::npos) {
			t.type = BINARY;
			t.v1 = find(d.substr(1, i-1));
			t.value = number(d.substr(i+1, d.size()-i-2));
		} else if ((i = d.find('<')) != std::string::npos) {
			t.type = THRESHOLD;
			t.v1 = find(d.substr(i+1, d.size()-i-2));
			t.value = number(d.substr(1, i-1));
		} else if ((i = d.find('\'')) != std::string::npos) {
			t.type = HINGE;
			t.v1 = find(d.substr(i+1));
		} else if ((i = d.find('`')) != std::string::npos) {
			t.type = HINGE;
			t.v1 = find(d.substr(i+1));
			t.reverse = true;
			double mn = t.min;
			t.min = -t.max;
			t.max = -mn;
		} else if (d == "linearPredictorNormalizer") {
			lpn = t.lambda;
			continue;
		} else if (d == "densityNormalizer") {
			dn = t.lambda;
			continue;
		} else if (d == "numBackgroundPoints") {
			continue;
		} else if (d == "entropy") {
			entropy = t.lambda;
			continue;
		} else {
			t.type = LINEAR;
			t.v1 = find(d);
			rangeIndex[t.v1] = (int)ranges.size();
			ranges.push_back({t.v1, t.min, t.max});
		}
		if (t.lambda != 0) terms.push_back(t);
	}
}


double Predictor::base(const std::vector<double> &x, size_t v, bool clamp, bool single) const {
	double val = x[v];
	if (!clamp) return val;
	const Range &r = ranges[rangeIndex[v]];
	if (val < r.min) return single ? (float) r.min : r.min;
	if (val > r.max) return single ? (float) r.max : r.max;
	return val;
}


double Predictor::predict1(const std::vector<double> &x, const PredictOptions &opt, bool clamp) const {
	bool single = !opt.fix[6];
	double sum = 0;
	for (const Term &t : terms) {
		double v = 0;
		if (t.type == BINARY) {
			v = (x[t.v1] == t.value) ? 1 : 0;
		} else if (t.type == THRESHOLD) {
			// QUIRK 4: this is ">" when fitting the model
			v = (x[t.v1] > t.value || (x[t.v1] == t.value && !opt.fix[4])) ? 1 : 0;
		} else if (t.type == HINGE) {
			double d = t.reverse ? -x[t.v1] : x[t.v1];
			v = (d <= t.min) ? 0.0 : (d - t.min) / (t.max - t.min);
			if (clamp && d > t.max) v = 1;
		} else {
			if (t.type == LINEAR) {
				v = x[t.v1];
			} else if (t.type == SQUARE) {
				v = base(x, t.v1, clamp && t.clamp1, single);
				v = v * v;
			} else if (t.type == POLYHEDRAL) {
				v = base(x, t.v1, clamp && t.clamp1, single);
				v = (v - v * v) / 4.0;
			} else {
				v = base(x, t.v1, clamp && t.clamp1, single) * base(x, t.v2, clamp && t.clamp2, single);
			}
			v = (v - t.min) / (t.max - t.min);
			if (clamp) {
				if (v < 0) v = 0;
				if (v > 1) v = 1;
			}
		}
		sum += t.lambda * v;
	}
	if (opt.exponent) return sum - lpn;
	double pred = std::exp(sum - lpn) / dn;
	if (pred > 1) pred = 1;
	if (entropy != -1) {
		if (opt.format == PredictOptions::LOGISTIC) {
			double v = pred * std::exp(entropy);
			pred = opt.prevalence * v / ((1 - opt.prevalence) + opt.prevalence * v);
		} else if (opt.format == PredictOptions::CLOGLOG) {
			pred = 1 - std::exp(-pred * std::exp(entropy));
		}
	}
	if (!std::isfinite(pred)) pred = (sum > lpn) ? 1 : 0;
	return pred;
}


// QUIRK 6: the environmental data and the predictions are single precision
double Predictor::predict(std::vector<double> x, const PredictOptions &opt) const {
	bool single = !opt.fix[6];
	if (single) {
		for (double &d : x) d = (float) d;
	}
	double pred = predict1(x, opt, opt.doclamp);
	double noclamp = pred;
	if (opt.doclamp && (opt.minclamping || opt.fade)) noclamp = predict1(x, opt, false);
	double clamped = pred;
	if (opt.minclamping && noclamp < pred) pred = noclamp;
	if (!opt.extrapolate) {
		for (const Range &r : ranges) {
			if (x[r.var] < r.min || x[r.var] > r.max) {
				pred = opt.exponent ? -100 : 0;
				break;
			}
		}
	}
	if (opt.fade) {
		pred -= std::fabs(clamped - noclamp);
		if (pred < 0 && !opt.exponent) pred = 0;
	}
	return single ? (float) pred : pred;
}

}
