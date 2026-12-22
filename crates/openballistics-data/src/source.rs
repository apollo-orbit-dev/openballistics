// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The reports the data are taken from.

/// A report of the US Army Ballistic Research Laboratory (BRL), Aberdeen
/// Proving Ground, Maryland, from which data in this crate are taken.
///
/// The three reports are approved for public release with unlimited
/// distribution and are works of the US Government. They are available
/// from the Defense Technical Information Center (DTIC) under the
/// accession number given here.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct Source {
    report_number: &'static str,
    title: &'static str,
    author: &'static str,
    month: &'static str,
    year: u16,
    dtic_accession: &'static str,
    citation: &'static str,
}

impl Source {
    /// The report number, for example `BRL-MR-3733` (a BRL Memorandum
    /// Report).
    #[must_use]
    pub fn report_number(&self) -> &'static str {
        self.report_number
    }

    /// The title of the report.
    #[must_use]
    pub fn title(&self) -> &'static str {
        self.title
    }

    /// The author of the report.
    #[must_use]
    pub fn author(&self) -> &'static str {
        self.author
    }

    /// The month of publication printed on the cover.
    #[must_use]
    pub fn month(&self) -> &'static str {
        self.month
    }

    /// The year of publication.
    #[must_use]
    pub fn year(&self) -> u16 {
        self.year
    }

    /// The DTIC accession number, for example `ADA205633`.
    #[must_use]
    pub fn dtic_accession(&self) -> &'static str {
        self.dtic_accession
    }

    /// The full citation, as one line of text.
    #[must_use]
    pub fn citation(&self) -> &'static str {
        self.citation
    }
}

/// BRL-MR-3733: the 7.62 mm match bullets.
pub(crate) static BRL_MR_3733: Source = Source {
    report_number: "BRL-MR-3733",
    title: "The Aerodynamic Characteristics of 7.62mm Match Bullets",
    author: "Robert L. McCoy",
    month: "December",
    year: 1988,
    dtic_accession: "ADA205633",
    citation: "R. L. McCoy, \"The Aerodynamic Characteristics of 7.62mm Match Bullets\", \
               Memorandum Report BRL-MR-3733, US Army Ballistic Research Laboratory, Aberdeen \
               Proving Ground, Maryland, December 1988 (DTIC ADA205633)",
};

/// BRL-MR-3810: the caliber .50 projectiles.
pub(crate) static BRL_MR_3810: Source = Source {
    report_number: "BRL-MR-3810",
    title: "The Aerodynamic Characteristics of .50 Ball, M33, API, M8, and APIT, M20 Ammunition",
    author: "Robert L. McCoy",
    month: "January",
    year: 1990,
    dtic_accession: "ADA219106",
    citation: "R. L. McCoy, \"The Aerodynamic Characteristics of .50 Ball, M33, API, M8, and \
               APIT, M20 Ammunition\", Memorandum Report BRL-MR-3810, US Army Ballistic \
               Research Laboratory, Aberdeen Proving Ground, Maryland, January 1990 (DTIC \
               ADA219106)",
};

/// BRL-MR-3476: the 5.56 mm NATO projectiles.
pub(crate) static BRL_MR_3476: Source = Source {
    report_number: "BRL-MR-3476",
    title: "Aerodynamic and Flight Dynamic Characteristics of the New Family of 5.56mm NATO \
            Ammunition",
    author: "Robert L. McCoy",
    month: "October",
    year: 1985,
    dtic_accession: "ADA162133",
    citation: "R. L. McCoy, \"Aerodynamic and Flight Dynamic Characteristics of the New Family \
               of 5.56mm NATO Ammunition\", Memorandum Report BRL-MR-3476, US Army Ballistic \
               Research Laboratory, Aberdeen Proving Ground, Maryland, October 1985 (DTIC \
               ADA162133)",
};
