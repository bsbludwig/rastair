use std::fmt::{self};
use tracing::instrument;

impl super::Rastair1BedFormat {
    #[instrument(level = "debug", skip(self), fields(contig=%self.contig, pos=self.pos))]
    pub fn sanity_check(&self) -> Option<Errors> {
        let mut errors = vec![];

        // Adjusted counts are whole reads within half a read of β; raw counts
        // also hold a variant's reads, which only adds to `mod`. `convert`
        // reads β back as an `f32`, hence the tolerance.
        if let Some(beta) = self.beta {
            let (modified, total) = (f64::from(self.r#mod), f64::from(self.unmod + self.r#mod));
            if total == 0. {
                errors.push(format!("Beta without reads: beta={beta}"));
            } else if *beta > (modified + 0.5) / total + 1e-6 {
                errors.push(format!(
                    "Beta above its counts: beta={}, mod={}, unmod={}",
                    beta, self.r#mod, self.unmod
                ));
            }
        }

        if self.coverage < (self.unmod + self.r#mod + self.no_snp + self.snp) as usize {
            errors.push(format!(
                "Coverage mismatch: coverage={}, unmod+mod+no_snp+snp={}",
                self.coverage,
                self.unmod + self.r#mod + self.no_snp + self.snp
            ));
        }

        if errors.is_empty() { None } else { Some(Errors(errors)) }
    }
}

pub struct Errors(Vec<String>);

impl fmt::Display for Errors {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for error in &self.0 {
            writeln!(f, "- {}", error)?;
        }
        Ok(())
    }
}
