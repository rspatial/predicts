// The functions that are called from R. See maxent.h

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include "maxent.h"

using namespace maxent;

static void check_interrupt() {
	Rcpp::checkUserInterrupt();
}

static std::vector<dvec> get_columns(const Rcpp::NumericMatrix &x) {
	std::vector<dvec> out(x.ncol());
	for (int j=0; j<x.ncol(); j++) {
		out[j].assign(x.begin() + (size_t)j * x.nrow(), x.begin() + (size_t)(j+1) * x.nrow());
	}
	return out;
}

static Fix get_fix(Rcpp::List p) {
	Fix out;
	Rcpp::IntegerVector f = p["fix"];
	for (int i : f) out.add(i);
	return out;
}

static Params get_params(Rcpp::List p) {
	Params out;
	out.linear = Rcpp::as<bool>(p["linear"]);
	out.quadratic = Rcpp::as<bool>(p["quadratic"]);
	out.product = Rcpp::as<bool>(p["product"]);
	out.threshold = Rcpp::as<bool>(p["threshold"]);
	out.hinge = Rcpp::as<bool>(p["hinge"]);
	out.polyhedral = Rcpp::as<bool>(p["polyhedral"]);
	out.autofeature = Rcpp::as<bool>(p["autofeature"]);
	out.doclamp = Rcpp::as<bool>(p["doclamp"]);
	out.addsamples = Rcpp::as<bool>(p["addsamplestobackground"]);
	out.addallsamples = out.addsamples && Rcpp::as<bool>(p["addallsamplestobackground"]);
	out.dosqrtcat = Rcpp::as<bool>(p["dosqrtcat"]);
	out.logistic = Rcpp::as<std::string>(p["outputformat"]) == "logistic";
	out.lq2lqpt = Rcpp::as<int>(p["lq2lqptthreshold"]);
	out.l2lq = Rcpp::as<int>(p["l2lqthreshold"]);
	out.hingethr = Rcpp::as<int>(p["hingethreshold"]);
	out.maxiter = Rcpp::as<int>(p["maximumiterations"]);
	out.parallelfreq = Rcpp::as<int>(p["parallelupdatefrequency"]);
	out.betamultiplier = Rcpp::as<double>(p["betamultiplier"]);
	out.convergence = Rcpp::as<double>(p["convergencethreshold"]);
	out.prevalence = Rcpp::as<double>(p["defaultprevalence"]);
	out.beta_threshold = Rcpp::as<double>(p["beta_threshold"]);
	out.beta_categorical = Rcpp::as<double>(p["beta_categorical"]);
	out.beta_lqp = Rcpp::as<double>(p["beta_lqp"]);
	out.beta_hinge = Rcpp::as<double>(p["beta_hinge"]);
	out.bias = (BiasType) Rcpp::as<int>(p["biastype"]);
	out.fix = get_fix(p);
	Rcpp::NumericVector fb = p["featurebeta"];
	if (fb.size() > 0) {
		std::vector<std::string> nms = Rcpp::as<std::vector<std::string>>(fb.names());
		for (int i=0; i<fb.size(); i++) out.featurebeta[nms[i]] = fb[i];
	}
	return out;
}

static PredictOptions get_options(Rcpp::List p) {
	PredictOptions out;
	std::string f = Rcpp::as<std::string>(p["outputformat"]);
	out.format = (f == "raw") ? PredictOptions::RAW : (f == "logistic") ? PredictOptions::LOGISTIC : PredictOptions::CLOGLOG;
	out.doclamp = Rcpp::as<bool>(p["doclamp"]);
	out.extrapolate = Rcpp::as<bool>(p["extrapolate"]);
	out.minclamping = Rcpp::as<bool>(p["minclamping"]);
	out.fade = Rcpp::as<bool>(p["fadebyclamping"]);
	out.exponent = Rcpp::as<bool>(p["exponent"]);
	out.prevalence = Rcpp::as<double>(p["defaultprevalence"]);
	out.fix = get_fix(p);
	return out;
}


// the values that go in the "maxentResults.csv" file
struct Results {
	std::vector<std::string> names, values;
	bool round = true;
	// QUIRK 14: results are rounded to four decimals
	std::string format(double value) const { return round ? format_fixed(value, 4) : to_string_java(value); }
	void add(const std::string &name, const std::string &value) {
		names.push_back(name);
		values.push_back(value);
	}
	void add(const std::string &name, double value) { add(name, std::isfinite(value) ? format(value) : "na"); }
	void addint(const std::string &name, size_t value) { add(name, std::to_string(value)); }
};


// "pbias" and "bbias" have the sampling bias for the presence and background records, or no values
// [[Rcpp::export(name=".maxent_fit")]]
Rcpp::List maxent_fit(Rcpp::NumericMatrix presence, Rcpp::NumericMatrix background, Rcpp::NumericMatrix test,
		std::vector<double> pbias, std::vector<double> bbias, std::vector<std::string> names, std::vector<bool> categorical, Rcpp::List params, bool full) {

	Data d;
	d.names = names;
	d.categorical = categorical;
	d.presence = get_columns(presence);
	d.background = get_columns(background);
	d.presenceBias = pbias;
	d.backgroundBias = bbias;
	if (test.nrow() > 0) d.test = get_columns(test);
	bool hastest = d.ntest() > 0;
	Params p = get_params(params);
	// QUIRK 21
	bool fill = p.addsamples && !p.fix[21] && !d.allComplete();
	if (fill) d.fillMissing(p.addallsamples);

	Model m(d, p, check_interrupt);
	m.fit();
	std::vector<std::string> lambdas = m.lambdas();
	if (!full) {
		return Rcpp::List::create(Rcpp::Named("lambdas") = lambdas);
	}

	size_t nv = d.nvar();
	dvec back = m.pointDensity();
	AUC trainauc = getAUC(m.sampleDensity(false), back, p.fix);
	AUC testauc;
	double testgain = 0;
	if (hastest) {
		testauc = getAUC(m.sampleDensity(true), back, p.fix);
		testgain = m.testGain();
	}
	Evaluation ev = evaluate(m, d, p);
	dvec contribution = m.contributions();
	// QUIRK 15: always with the default output format
	PredictOptions opt;
	opt.fix = p.fix;
	dvec importance = permutationImportance(d, lambdas, opt, check_interrupt);

	Results r;
	r.round = !p.fix[14];
	r.addint("#Training samples", d.npres());
	r.add("Regularized training gain", m.gain);
	r.add("Unregularized training gain", m.unregularizedGain);
	r.addint("Iterations", m.iterations);
	r.add("Training AUC", trainauc.auc);
	if (hastest) {
		r.addint("#Test samples", d.ntest());
		r.add("Test gain", testgain);
		r.add("Test AUC", testauc.auc);
		r.add("AUC Standard Deviation", testauc.sd);
	}
	r.addint("#Background points", m.npoints);
	for (size_t i=0; i<nv; i++) r.add(names[i] + " contribution", contribution[i]);
	for (size_t i=0; i<nv; i++) r.add(names[i] + " permutation importance", importance[i]);

	Rcpp::NumericMatrix jackknife(0, 6);
	if (Rcpp::as<bool>(params["jackknife"]) && nv > 1) {
		jackknife = Rcpp::NumericMatrix((int)nv, 6);
		for (size_t i=0; i<nv; i++) {
			for (int only=0; only<2; only++) {
				std::vector<size_t> vars;
				for (size_t j=0; j<nv; j++) if ((j == i) == (only == 1)) vars.push_back(j);
				// The points that were added to the background are those for the full model
				Data dj = d.subset(vars);
				for (size_t j=0; j<vars.size(); j++) dj.background[j] = m.points[vars[j]];
				dj.backgroundBias = m.pointBias;
				Params pj = p;
				pj.addsamples = pj.addallsamples = false;
				try {
					Model mj(dj, pj, check_interrupt);
					mj.fit();
					jackknife(i, only) = mj.gain;
					if (hastest) {
						jackknife(i, 2+only) = mj.testGain();
						jackknife(i, 4+only) = getAUC(mj.sampleDensity(true), mj.pointDensity(), p.fix).auc;
					}
				} catch (const no_features &) {
					// for example, a single variable with only product features
					for (int k=0; k<3; k++) jackknife(i, 2*k+only) = NA_REAL;
				}
			}
		}
		const char* labels[] = {"Training gain", "Test gain", "AUC"};
		for (int k=0; k<(hastest ? 3 : 1); k++) {
			for (size_t i=0; i<nv; i++) r.add(std::string(labels[k]) + " without " + names[i], jackknife(i, 2*k));
			for (size_t i=0; i<nv; i++) r.add(std::string(labels[k]) + " with only " + names[i], jackknife(i, 2*k+1));
		}
	}

	r.add("Entropy", m.entropy);
	r.add("Prevalence (average probability of presence over background sites)", m.prevalence());
	std::string transform = p.logistic ? "Logistic" : "Cloglog";
	for (const Threshold &t : ev.thresholds) {
		bool ok = t.threshold != -1;
		auto add = [&](const std::string &name, double value) { r.add(t.name + " " + name, ok ? r.format(value) : "na"); };
		add("cumulative threshold", t.cumulative);
		add(transform + " threshold", t.probability);
		add("area", t.area);
		add("training omission", t.trainomission);
		if (hastest) {
			add("test omission", t.testomission);
			r.add(t.name + " binomial probability", ok ? format_scientific(t.binomial, 3) : "na");
		}
	}

	auto probability = [&](dvec v) {
		for (double &x : v) x = m.occurrenceProbability(x);
		return v;
	};
	Rcpp::NumericMatrix raw2cum(0, 2);
	if (p.fix[18]) {
		raw2cum = Rcpp::NumericMatrix((int)m.npoints, 2);
		for (size_t i=0; i<m.npoints; i++) {
			raw2cum(i, 0) = ev.backgroundRaw[i];
			raw2cum(i, 1) = ev.backgroundCumulative[i];
		}
	}
	ev.backgroundRaw.resize(d.nback());
	ev.backgroundCumulative.resize(d.nback());

	Rcpp::List out;
	out["lambdas"] = lambdas;
	out["names"] = r.names;
	out["results"] = r.values;
	out["omission"] = ev.omission;
	out["curve"] = Rcpp::DataFrame::create(Rcpp::Named("cumulative") = ev.curve[0], Rcpp::Named("area") = ev.curve[1],
		Rcpp::Named("training") = ev.curve[2], Rcpp::Named("test") = ev.curve[3]);
	out["presence"] = Rcpp::DataFrame::create(Rcpp::Named("raw") = ev.presenceRaw,
		Rcpp::Named("cumulative") = ev.presenceCumulative, Rcpp::Named("probability") = probability(ev.presenceRaw));
	out["test"] = Rcpp::DataFrame::create(Rcpp::Named("raw") = ev.testRaw,
		Rcpp::Named("cumulative") = ev.testCumulative, Rcpp::Named("probability") = probability(ev.testRaw));
	out["background"] = Rcpp::DataFrame::create(Rcpp::Named("raw") = ev.backgroundRaw,
		Rcpp::Named("cumulative") = ev.backgroundCumulative, Rcpp::Named("probability") = probability(ev.backgroundRaw));
	out["raw2cum"] = raw2cum;
	out["jackknife"] = jackknife;
	out["featuretypes"] = m.featureTypes();
	out["betas"] = Rcpp::NumericVector::create(Rcpp::Named("linear/quadratic/product") = m.beta_lqp,
		Rcpp::Named("categorical") = m.beta_cat, Rcpp::Named("threshold") = m.beta_thr, Rcpp::Named("hinge") = m.beta_hge);
	out["maxauc"] = trainauc.max;
	std::vector<int> added(m.added.begin(), m.added.end());
	for (int &i : added) i++;
	out["added"] = added;
	if (fill) {
		Rcpp::NumericMatrix filled = Rcpp::clone(presence);
		for (size_t j=0; j<nv; j++) std::copy(d.presence[j].begin(), d.presence[j].end(), filled.column(j).begin());
		out["presencedata"] = filled;
	}
	return out;
}


// [[Rcpp::export(name=".maxent_predict_cpp")]]
Rcpp::NumericVector maxent_predict(std::vector<std::string> lambdas, Rcpp::NumericMatrix x, std::vector<std::string> names, Rcpp::List params) {
	Predictor m(lambdas, names);
	PredictOptions opt = get_options(params);
	int n = x.nrow(), nv = x.ncol();
	Rcpp::NumericVector out(n);
	dvec row(nv);
	for (int i=0; i<n; i++) {
		if (i % 10000 == 0) check_interrupt();
		for (int j=0; j<nv; j++) row[j] = x(i, j);
		out[i] = m.predict(row, opt);
	}
	return out;
}


// Returns, for each replicate, the (one-based) indices of the training and test records
// [[Rcpp::export(name=".maxent_split")]]
Rcpp::List maxent_split(int n, int k, std::string type, int testpercent, double seed) {
	std::vector<Split> s;
	if (type == "single") {
		s.push_back(randomTest(n, testpercent, (long long)seed));
	} else if (type == "crossvalidate") {
		s = crossValidation(n, k, (long long)seed);
	} else {
		s = replicate(n, k, type == "bootstrap", testpercent, (long long)seed);
	}
	Rcpp::List out(s.size());
	for (size_t i=0; i<s.size(); i++) {
		for (int &j : s[i].train) j++;
		for (int &j : s[i].test) j++;
		out[i] = Rcpp::List::create(Rcpp::Named("train") = s[i].train, Rcpp::Named("test") = s[i].test);
	}
	return out;
}
