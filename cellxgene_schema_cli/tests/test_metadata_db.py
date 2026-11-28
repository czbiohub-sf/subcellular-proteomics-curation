import json
from unittest import mock

import pytest
from cellxgene_schema import metadata_db


def crossref_response(message: dict):
    """Stand-in for the object urllib.request.urlopen returns for a CrossRef work."""
    response = mock.MagicMock()
    response.read.return_value = json.dumps({"status": "ok", "message": message}).encode()
    response.__enter__.return_value = response
    return response


def lookup(message: dict, doi: str = "10.1234/example") -> dict:
    with mock.patch.object(metadata_db.urllib.request, "urlopen", return_value=crossref_response(message)) as urlopen:
        result = metadata_db.get_doi_metadata(doi)
    urlopen.assert_called_once()
    return result


JOURNAL_ARTICLE = {
    "type": "journal-article",
    "title": ["Dynamic Organellar Mapping in yeast"],
    "container-title": ["Nature Communications"],
    "publisher": "Springer Science and Business Media LLC",
    "issued": {"date-parts": [[2025, 12, 2]]},
    "author": [{"given": "Anna", "family": "Platzek"}, {"given": "Sebastian", "family": "Schuck"}],
}

# A bioRxiv preprint as CrossRef returns it: no journal, the server is under "institution".
PREPRINT = {
    "type": "posted-content",
    "subtype": "preprint",
    "title": ["grassp: A graph-based framework unifies subcellular proteomics across assays and studies"],
    "container-title": [],
    "institution": [{"name": "bioRxiv"}],
    "publisher": "openRxiv",
    "posted": {"date-parts": [[2026, 11, 28]]},
    "issued": {"date-parts": [[2026, 11, 28]]},
    "author": [{"given": "Max", "family": "Frank"}, {"given": "Duo", "family": "Peng"}],
}


class TestGetDoiMetadata:
    def test_journal_article(self):
        assert lookup(JOURNAL_ARTICLE) == {
            "publication_title": "Dynamic Organellar Mapping in yeast",
            "publication_journal": "Nature Communications",
            "publication_date": "2025-12-2",
            "publication_authors": ["Anna Platzek", "Sebastian Schuck"],
        }

    def test_preprint_uses_the_preprint_server_as_journal(self):
        assert lookup(PREPRINT) == {
            "publication_title": "grassp: A graph-based framework unifies subcellular proteomics across assays and studies",
            "publication_journal": "bioRxiv",
            "publication_date": "2026-11-28",
            "publication_authors": ["Max Frank", "Duo Peng"],
        }

    @pytest.mark.parametrize("institution", [None, [], [{}], [{"name": ""}]])
    def test_preprint_without_a_server_name_uses_the_publisher(self, institution):
        message = {**PREPRINT, "institution": institution}
        if institution is None:
            del message["institution"]
        assert lookup(message)["publication_journal"] == "openRxiv"

    @pytest.mark.parametrize("container_title", [None, [], [""]])
    def test_other_work_without_a_journal_is_unknown_not_an_error(self, container_title):
        message = {**JOURNAL_ARTICLE, "type": "dataset", "container-title": container_title}
        result = lookup(message)
        assert "error" not in result
        assert result["publication_journal"] == "Unknown Journal"

    @pytest.mark.parametrize("title", [None, []])
    def test_missing_title(self, title):
        assert lookup({**JOURNAL_ARTICLE, "title": title})["publication_title"] == "Unknown Title"

    @pytest.mark.parametrize(
        "dates,expected",
        [
            ({"issued": {"date-parts": [[2024]]}}, "2024"),
            ({"issued": {"date-parts": [[2024, 3]]}}, "2024-3"),
            ({"issued": {"date-parts": [[None]]}, "published": {"date-parts": [[2023, 5, 1]]}}, "2023-5-1"),
            ({"issued": {"date-parts": [[None]]}, "posted": {"date-parts": [[2022, 1, 9]]}}, "2022-1-9"),
            ({"issued": {"date-parts": [[None]]}}, "Unknown Date"),
            ({"issued": {}}, "Unknown Date"),
            ({}, "Unknown Date"),
        ],
    )
    def test_publication_date(self, dates, expected):
        message = {k: v for k, v in JOURNAL_ARTICLE.items() if k != "issued"}
        assert lookup({**message, **dates})["publication_date"] == expected

    def test_group_and_incomplete_authors(self):
        authors = [{"name": "The UniProt Consortium"}, {"family": "Frank"}, {"given": "Duo", "family": "Peng"}, {}]
        result = lookup({**JOURNAL_ARTICLE, "author": authors})
        assert result["publication_authors"] == ["The UniProt Consortium", "Frank", "Duo Peng"]
        assert lookup({k: v for k, v in JOURNAL_ARTICLE.items() if k != "author"})["publication_authors"] == []

    @pytest.mark.parametrize(
        "doi_input",
        ["10.64898/2026.11.23.768756", "https://doi.org/10.64898/2026.11.23.768756", "doi:10.64898/2026.11.23.768756"],
    )
    def test_doi_is_extracted_from_urls(self, doi_input):
        with mock.patch.object(
            metadata_db.urllib.request, "urlopen", return_value=crossref_response(PREPRINT)
        ) as urlopen:
            metadata_db.get_doi_metadata(doi_input)
        urlopen.assert_called_once_with("https://api.crossref.org/works/10.64898/2026.11.23.768756")

    def test_invalid_doi_is_reported_without_a_request(self):
        with mock.patch.object(metadata_db.urllib.request, "urlopen") as urlopen:
            assert metadata_db.get_doi_metadata("not a doi") == {"error": "Invalid DOI format"}
        urlopen.assert_not_called()

    def test_failed_request_is_reported_as_an_error(self):
        with mock.patch.object(metadata_db.urllib.request, "urlopen", side_effect=OSError("HTTP Error 404: Not Found")):
            assert metadata_db.get_doi_metadata("10.1234/missing") == {"error": "HTTP Error 404: Not Found"}
