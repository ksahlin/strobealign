use crate::math::normal_pdf;

// 20 corresponds to a value of log(normal_pdf(x, mu, sigma)) of more than 5 stddevs away (for most reasonable values of stddev)
pub const IMPROPER_PAIR_PENALTY10: f32 = -10.0;
pub const IMPROPER_PAIR_PENALTY20: f64 = -20.0;

/// Estimator for a normal distribution, used for insert sizes.
#[derive(Debug)]
pub struct InsertSizeDistribution {
    pub sample_size: usize,
    pub mu: f32,
    pub sigma: f32,
    variance: f32,
    sse: f32,
}

impl Default for InsertSizeDistribution {
    fn default() -> Self {
        InsertSizeDistribution {
            sample_size: 0,
            mu: 300.0,
            sigma: 100.0,
            variance: 10_000.0,
            sse: 10_000.0,
        }
    }
}

impl InsertSizeDistribution {
    pub fn new() -> Self {
        InsertSizeDistribution::default()
    }

    /// Add a new observation
    pub fn update(&mut self, insert_size: usize) {
        if insert_size >= 2000 {
            return;
        }
        if self.sample_size > 0 {
            let insert_size = insert_size as f32;
            let e = insert_size - self.mu;
            self.mu += e / self.sample_size as f32;
            self.sse += e * (insert_size - self.mu);
            if self.sample_size > 1 {
                self.variance = self.sse / (self.sample_size as f32 - 1.0);
            } else {
                self.variance = self.sse;
            }
            self.sigma = self.variance.sqrt();
        }
        self.sample_size += 1;

        debug_assert!(self.mu >= 0.0);
        debug_assert!(self.sse >= 0.0);
    }

    pub fn from_mu_and_sigma(mu: f32, sigma: f32) -> Self {
        InsertSizeDistribution {
            mu,
            sigma,
            sample_size: 2,
            variance: sigma * sigma,
            sse: sigma * sigma,
        }
    }

    pub fn five_sigma(&self) -> f32 {
        self.mu + 5.0 * self.sigma
    }

    pub fn is_proper6(&self, insert_size: usize) -> bool {
        insert_size <= (self.mu + self.sigma * 6.0) as usize
    }

    pub fn is_proper10(&self, insert_size: usize) -> bool {
        (insert_size as f32) < self.mu + 10.0 * self.sigma
    }

    pub fn is_proper10usize(&self, insert_size: usize) -> bool {
        insert_size < (self.mu + 10.0 * self.sigma) as usize
    }

    pub fn is_proper10le(&self, insert_size: usize) -> bool {
        (insert_size as f32) <= (self.mu + 10.0 * self.sigma).ceil()
    }

    pub fn is_proper4(&self, insert_size: usize) -> bool {
        (insert_size as f32) < self.mu + 4.0 * self.sigma
    }

    pub fn proper_pair_bonus_nomax(&self, insert_size: usize) -> f32 {
        normal_pdf(insert_size as f32, self.mu, self.sigma).ln()
    }

    pub fn proper_pair_bonus(&self, insert_size: usize) -> f64 {
        0.001f64.max((normal_pdf(insert_size as f32, self.mu, self.sigma) + 1.0).ln() as f64)
    }

    pub fn proper_pair_bonus2(&self, insert_size: usize) -> f64 {
        (-20.0f64 + 0.001).max(normal_pdf(insert_size as f32, self.mu, self.sigma).ln() as f64)
    }
}
